"""
Co-registration of a series of orthomosaics with AROSICS: local (grid of tie points, COREG_LOCAL) or global (one
shift for the whole mosaic, COREG).

Each mosaic (target) is aligned on a reference, at its own resolution; the reference is first aggregated to a
coarse resolution (0.5 m by default) and converted to grey (mean of the RGB bands): at 5 cm the result is
practically the same, and the computation is many times faster. Three ways to choose the reference:

  previous  the last mosaic already aligned (in time) that covers enough of the site (min_ref_coverage of the
            largest mosaic); the first mosaic is the anchor of the series (or is aligned on `reference` if given);
  fixed     one raster for all the mosaics (an RGB mosaic, or a single-band raster such as a lidar model);
  nearest   in a folder of dated rasters (date YYYYMMDD in the file name): the one closest in time (before or after).

A journal (align_journal.csv) records each mosaic as soon as it is aligned: running align_series() again resumes
where it stopped, and retries the failed mosaics.
"""
import csv
import os
import re
import shutil
import sys
import time

DATE_RE = re.compile(r'(?<!\d)(\d{4})(0[1-9]|1[0-2])(0[1-9]|[12]\d|3[01])(?!\d)')
GTIFF_OPTIONS = ['COMPRESS=LZW', 'BIGTIFF=IF_SAFER', 'TILED=YES']
JOURNAL_FIELDS = ['epoch', 'date', 'chunk', 'file', 'reference', 'transform_from', 'method', 'status', 'n_candidates',
                  'n_points', 'rejected_pct', 'reliability', 'shift_x_m', 'shift_y_m', 'shift_max_m', 'coverage_ha',
                  'seconds', 'message', 'dem', 'versions']
QUALITY_FIELDS = ('n_candidates', 'n_points', 'rejected_pct', 'reliability', 'shift_x_m', 'shift_y_m', 'shift_max_m')


def log(*a):
    print(*a, flush=True)


try:
    from osgeo import gdal as _gdal
    _gdal.UseExceptions()
except Exception:  # noqa: BLE001 - GDAL is checked by canobs_setup()
    pass


N_CORES, MAX_MEMORY_GB = 'auto', 'auto'          # set by align_series()
_LAST_CPUS = None                                 # last choice of processes printed (printed again only if it changes)

# Default sizes of the AROSICS parameters, in metres: converted to pixels of the matching resolution (window_size,
# max_shift) or of each mosaic (grid_res), so that they cover the same distance whatever the pixel size
DEFAULT_M = {'window_local': 100.0, 'window_global': 256.0, 'max_shift': 30.0, 'grid': 10.0}
MIN_REF_RESOLUTION = 0.5                          # the matching is never done finer than this (m)


def n_cpus(n=None, images=()):
    """
    AROSICS processes: n (integer), or 'auto': processors minus a few, limited by the memory (each process holds
    the band used for the matching of the target and the reference: about 2 x their size + 0.3 GB); at most 60 on
    Windows (limit of its process pool).
    """
    from .resources import auto_workers
    n = N_CORES if n in (None, 'auto') else n
    per = 0.3
    try:
        from osgeo import gdal
        for p in images:
            ds = gdal.Open(p)
            per += 2 * ds.RasterXSize * ds.RasterYSize * gdal.GetDataTypeSize(ds.GetRasterBand(1).DataType) / 8 / 1e9
            ds = None
    except Exception:  # noqa: BLE001 - size unknown: default estimate
        per = 2.0
    global _LAST_CPUS
    k, why = auto_workers(per, n, MAX_MEMORY_GB, cap=60 if sys.platform == 'win32' else None)
    if why != _LAST_CPUS:
        log(f'    AROSICS processes: {why}')
        _LAST_CPUS = why
    return k


def pixel_size(path, dst_wkt=None):
    """Pixel size of a raster (the larger of x and y), in the units of dst_wkt (WKT) if given, else its own."""
    from osgeo import gdal
    ds = gdal.Open(path)
    if dst_wkt:
        ds = gdal.AutoCreateWarpedVRT(ds, None, dst_wkt)
    gt = ds.GetGeoTransform()
    ds = None
    return max(abs(gt[1]), abs(gt[5]))


def _px(metres, res):
    """pixels covering `metres` at `res` m per pixel (at least 1)."""
    return max(1, int(round(metres / res)))


def _m(px, res):
    """'N px = M m' for the log."""
    return f'{px} px = {px * res:.0f} m'


def date_of(name):
    """YYYYMMDD found in a file name, None if absent."""
    m = DATE_RE.search(os.path.basename(name))
    return ''.join(m.groups()) if m else None


def list_rasters(folder):
    """Dated rasters of a folder, sorted by date then name: list of (date, epoch, path)."""
    out = []
    for f in sorted(os.listdir(folder)):
        if f.lower().endswith(('.tif', '.tiff')) and date_of(f):
            out.append((date_of(f), os.path.splitext(f)[0], os.path.join(folder, f)))
    return sorted(out)


def _write_error(e, path):
    """A GDAL write error ('TIFFAppendToStrip: Write error', 'No space left') made readable: free space, causes."""
    msg = str(e)
    if not re.search(r'Write error|No space left|WriteEncoded|write failed|Permission denied', msg, re.I):
        return e
    from .resources import disk_free_gb
    d = os.path.dirname(path)
    free = disk_free_gb([d])[d]
    return RuntimeError(f'cannot write {path}: ' + (f'{free:.1f} GB free on its disk; ' if free is not None else '')
                        + 'full disk, no right to write there, or a file locked by another program (antivirus, '
                          'QGIS). GDAL: ' + msg.splitlines()[0])


def srs_of(path):
    """Coordinate system of a raster (osr.SpatialReference), None if it has none."""
    from osgeo import gdal, osr
    ds = gdal.Open(path)
    wkt = ds.GetProjection()
    ds = None
    if not wkt:
        return None
    srs = osr.SpatialReference()
    srs.ImportFromWkt(wkt)
    srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return srs


def srs_name(srs):
    """'EPSG:32622' (or the name of the system) for the messages."""
    if srs is None:
        return 'no coordinate system'
    code = srs.GetAuthorityCode(None)
    return f'{srs.GetAuthorityName(None)}:{code}' if code else (srs.GetName() or 'unknown system')


def same_srs(a, b):
    return a is not None and b is not None and bool(a.IsSame(b))


def nodata_of(band):
    """
    No-data value of a band, None if there is none. A NaN declared on an integer band (written by terra in the
    mosaics of canobsR before 1.0, NAflag = NA) means none: NaN cannot be a value of these pixels.
    """
    import math
    from osgeo import gdal
    v = band.GetNoDataValue()
    if v is not None and math.isnan(v) and band.DataType in (gdal.GDT_Byte, gdal.GDT_UInt16, gdal.GDT_Int16,
                                                           gdal.GDT_UInt32, gdal.GDT_Int32):
        return None
    return v


def grey_reference(src, dst, res=0.5, dst_srs=None):
    """
    Writes the reference version of a raster: aggregated (mean) to res metres, one band (mean of the 3 first bands
    of an RGB raster; band 1 of a single-band raster). RGB: white background (255) = no data. dst_srs (WKT): made in
    this coordinate system (reprojection of a reference in another system), default the one of src. Returns the
    area with data, in hectares.
    """
    import numpy as np
    from osgeo import gdal
    gdal.UseExceptions()
    ds = gdal.Open(src)
    nb = ds.RasterCount
    b1 = ds.GetRasterBand(1)
    tmp = dst + '.tmp.tif'
    if nb >= 3:
        nodata = nodata_of(b1)
        nodata = 255 if nodata is None else nodata
        gdal.Warp(tmp, ds, xRes=res, yRes=res, resampleAlg='average', srcNodata=nodata, dstNodata=nodata,
                  warpOptions=['UNIFIED_SRC_NODATA=YES'], creationOptions=GTIFF_OPTIONS, dstSRS=dst_srs,
                  srcAlpha=nb == 4 and ds.GetRasterBand(4).GetColorInterpretation() == gdal.GCI_AlphaBand)
        t = gdal.Open(tmp)
        arr = np.stack([t.GetRasterBand(i + 1).ReadAsArray().astype(np.float32) for i in range(3)])
        nd = t.GetRasterBand(1).GetNoDataValue()
        mask = np.any(arr == nd, axis=0) if nd is not None else np.zeros(arr.shape[1:], bool)
        grey = np.clip(np.round(arr.mean(axis=0)), 0, 254).astype(np.uint8)
        grey[mask] = 255
        out_nd, dtype = 255, gdal.GDT_Byte
    else:
        nodata = nodata_of(b1)
        gdal.Warp(tmp, ds, xRes=res, yRes=res, resampleAlg='average', srcNodata=nodata, dstSRS=dst_srs,
                  dstNodata=-9999 if nodata is None else nodata, creationOptions=GTIFF_OPTIONS,
                  outputType=gdal.GDT_Float32)
        t = gdal.Open(tmp)
        grey = t.GetRasterBand(1).ReadAsArray().astype(np.float32)
        out_nd = t.GetRasterBand(1).GetNoDataValue()
        mask = (grey == out_nd) | ~np.isfinite(grey)
        grey[mask] = out_nd
        dtype = gdal.GDT_Float32
    drv = gdal.GetDriverByName('GTiff')
    o = drv.Create(dst, t.RasterXSize, t.RasterYSize, 1, dtype, GTIFF_OPTIONS)
    o.SetGeoTransform(t.GetGeoTransform())
    o.SetProjection(t.GetProjection())
    o.GetRasterBand(1).WriteArray(grey)
    o.GetRasterBand(1).SetNoDataValue(out_nd)
    o = t = ds = None
    os.remove(tmp)
    return float((~mask).sum()) * res * res / 1e4


def _geotransform(path):
    from osgeo import gdal
    ds = gdal.Open(path)
    gt = ds.GetGeoTransform()
    ds = None
    return gt


def coregister(ref, target, out, grid_res=200, window_size=200, max_shift=60, max_iter=100, n_cores=None,
               min_points=10, resampling='cubic', points_csv=None, min_reliability=60, vector_map=None):
    """
    Aligns `target` (RGB mosaic) on `ref` (grey reference from grey_reference()) with AROSICS COREG_LOCAL, writes
    the aligned mosaic `out` (same resolution as the target) and returns (statistics, transformation). The
    transformation (tie points in map coordinates) can be applied to other mosaics with apply_transform().
    """
    import numpy as np
    from arosics import COREG_LOCAL
    from osgeo import gdal
    ds = gdal.Open(target)
    s_nd = nodata_of(ds.GetRasterBand(1))
    s_nd = 255 if s_nd is None else s_nd
    s_band = 2 if ds.RasterCount >= 3 else 1               # green band of RGB mosaics: closest to luminance
    ds = None
    r = gdal.Open(ref)
    r_nd = nodata_of(r.GetRasterBand(1))
    r = None
    tmp = out + '.tmp.tif'
    from .resources import with_fewer_processes

    def run(k):
        c = COREG_LOCAL(ref, target, grid_res=grid_res, window_size=(window_size, window_size), max_shift=max_shift,
                        max_iter=max_iter, CPUs=k, nodata=(r_nd, s_nd), r_b4match=1, s_b4match=s_band,
                        min_reliability=min_reliability,
                        path_out=tmp, fmt_out='GTIFF', out_crea_options=GTIFF_OPTIONS, resamp_alg_calc='cubic',
                        resamp_alg_deshift=resampling, align_grids=False, q=False, progress=False, ignore_errors=True)
        c.calculate_spatial_shifts()
        return c
    crl = with_fewer_processes(run, n_cpus(n_cores, (ref, target)), log=log)
    tab = crl.CoRegPoints_table
    ok = tab[(tab['OUTLIER'] == False) & (tab['ABS_SHIFT'] != crl.outFillVal)] if 'OUTLIER' in tab else tab  # noqa: E712
    n = int(len(ok))
    if points_csv:
        tab.to_csv(points_csv, index=False)
    if vector_map:                 # map of the shifts of the valid tie points over the mosaic (also when it fails)
        save_vector_map(crl, vector_map, f'{os.path.basename(target)}: {n} valid tie points of {len(tab)}\n'
                                         f'arrows: shift x 15; colour: shift (m); no arrow: no valid tie point')
    if n < min_points:
        raise RuntimeError(f'only {n} valid tie points of {len(tab)} candidates (minimum {min_points}): mosaic too '
                           f'different from the reference (clouds, other season, little texture or overlap?)')
    crl.correct_shifts()
    os.replace(tmp, out)
    info = crl.coreg_info
    gt = _geotransform(target)
    gcps = [[gt[0] + g.GCPPixel * gt[1] + g.GCPLine * gt[2], gt[3] + g.GCPPixel * gt[4] + g.GCPLine * gt[5],
             g.GCPX, g.GCPY] for g in info['GCPList']]
    transform = {'gcps_map': gcps, 'reference projection': info['reference projection'],
                 'reference geotransform': list(info['reference geotransform']),
                 'reference grid': [list(map(float, x)) for x in info['reference grid']],
                 'mean_shifts_px': {k: float(v) for k, v in info['mean_shifts_px'].items()},
                 'mean_shifts_map': {k: float(v) for k, v in info['mean_shifts_map'].items()},
                 'nodata': s_nd}
    n_cand = int(len(tab))
    rel = None
    if 'RELIABILITY' in ok and n:
        r = ok['RELIABILITY'][ok['RELIABILITY'] != crl.outFillVal]
        rel = round(float(np.median(r)), 1) if len(r) else None
    stats = {'n_candidates': n_cand, 'n_points': n,
             'rejected_pct': round(100 * (1 - n / n_cand), 1) if n_cand else '',
             'reliability': '' if rel is None else rel,
             'shift_x_m': round(float(np.median(ok['X_SHIFT_M'])), 3),
             'shift_y_m': round(float(np.median(ok['Y_SHIFT_M'])), 3),
             'shift_max_m': round(float(np.max(np.abs(ok['ABS_SHIFT']))), 3)}
    return stats, transform


def _shift_copy(target, out, dx, dy):
    """Copy of target with its origin moved by (dx, dy) map units: a global shift, without resampling the pixels."""
    from osgeo import gdal
    tmp = out + '.tmp.tif'
    shutil.copy2(target, tmp)
    ds = gdal.Open(tmp, gdal.GA_Update)
    gt = list(ds.GetGeoTransform())
    gt[0] += dx
    gt[3] += dy
    ds.SetGeoTransform(gt)
    ds = None
    os.replace(tmp, out)


def save_vector_map(crl, path, title='', dpi=300, vector_scale=15):
    """
    JPEG map of the tie points of a local co-registration (AROSICS view_CoRegPoints): an arrow per valid tie point
    (direction and length of the shift, lengths multiplied by vector_scale) over the mosaic; the zones without arrow
    have no valid tie point (their shift is interpolated, or extrapolated, from the others). Never fails.
    """
    try:
        import matplotlib
        matplotlib.use('Agg')
        from matplotlib import pyplot as plt
        t0 = time.time()
        crl.view_CoRegPoints(shapes2plot='vectors', backgroundIm='tgt', vector_scale=vector_scale, title=title,
                             savefigPath=path, savefigDPI=dpi, showFig=False)
        plt.close('all')
        log(f'    map of the shifts: {path} ({time.time() - t0:.0f} s)')
    except Exception as e:  # noqa: BLE001 - the alignment is kept
        log(f'    (map of the shifts not made: {type(e).__name__}: {e})')


def coregister_global(ref, target, out, window_size=512, window_pos=None, max_shift=60, max_iter=100, n_cores=None,
                      min_reliability=50):
    """
    Global co-registration: one X/Y shift for the whole mosaic, measured by AROSICS COREG in one matching window
    (window_size pixels of the reference, at window_pos (x, y in map units) or at the centre of the overlap). The
    mosaic is not resampled: only its origin moves. Returns (statistics, transformation) like coregister().
    out None: only measured, nothing written.
    """
    from arosics import COREG
    from osgeo import gdal
    ds = gdal.Open(target)
    s_nd = nodata_of(ds.GetRasterBand(1))
    s_nd = 255 if s_nd is None else s_nd
    s_band = 2 if ds.RasterCount >= 3 else 1
    ds = None
    r = gdal.Open(ref)
    r_nd = nodata_of(r.GetRasterBand(1))
    r = None
    from .resources import with_fewer_processes

    def run(k):
        c = COREG(ref, target, ws=(window_size, window_size), wp=tuple(window_pos) if window_pos else (None, None),
                  max_shift=max_shift, max_iter=max_iter, CPUs=k, nodata=(r_nd, s_nd), r_b4match=1, s_b4match=s_band,
                  align_grids=False, q=True, ignore_errors=True)
        c.calculate_spatial_shifts()
        return c
    c = with_fewer_processes(run, n_cpus(n_cores, (ref, target)), log=log)
    if not c.success:
        raise RuntimeError('no shift found in the matching window (clouds, other season, little texture or overlap?)')
    rel = float(c.shift_reliability) if c.shift_reliability is not None else None
    if rel is not None and rel < min_reliability:
        raise RuntimeError(f'shift found, but its reliability is {rel:.0f} % (minimum {min_reliability} %)')
    dx, dy = float(c.x_shift_map), float(c.y_shift_map)
    if out:
        _shift_copy(target, out, dx, dy)
    transform = {'type': 'global', 'x_shift_map': dx, 'y_shift_map': dy}
    stats = {'n_candidates': '', 'n_points': '', 'rejected_pct': '', 'reliability': round(rel, 1) if rel is not None else '',
             'shift_x_m': round(dx, 3), 'shift_y_m': round(dy, 3), 'shift_max_m': round((dx ** 2 + dy ** 2) ** 0.5, 3)}
    return stats, transform


def apply_transform(transform, target, out, n_cores=None, resampling='cubic'):
    """
    Applies the transformation measured on another mosaic of the same Time-SIFT chunk (same geometry) to `target`
    (an orthomosaic, or an elevation model of the same date): global: the same shift of the origin; local: the tie
    points, in map coordinates, are converted to pixel coordinates of this raster, then AROSICS warps it.
    """
    if transform.get('type') == 'global':
        _shift_copy(target, out, transform['x_shift_map'], transform['y_shift_map'])
        return
    from arosics import DESHIFTER
    from osgeo import gdal
    ds = gdal.Open(target)
    nodata = nodata_of(ds.GetRasterBand(1))
    if nodata is None:
        nodata = transform.get('nodata', 255) if ds.RasterCount >= 3 else -9999
    ds = None
    gt = _geotransform(target)
    det = gt[1] * gt[5] - gt[2] * gt[4]
    gcps = []
    for xs, ys, xd, yd in transform['gcps_map']:
        dx, dy = xs - gt[0], ys - gt[3]
        px = (dx * gt[5] - dy * gt[2]) / det
        ln = (dy * gt[1] - dx * gt[4]) / det
        gcps.append(gdal.GCP(xd, yd, 0, px, ln))
    info = {'GCPList': gcps, 'reference projection': transform['reference projection'],
            'reference geotransform': transform['reference geotransform'],
            'reference grid': transform['reference grid'], 'mean_shifts_px': transform['mean_shifts_px'],
            'mean_shifts_map': transform['mean_shifts_map'], 'success': True}
    tmp = out + '.tmp.tif'
    from .resources import with_fewer_processes
    with_fewer_processes(lambda k: DESHIFTER(target, info, path_out=tmp, fmt_out='GTIFF', out_crea_options=GTIFF_OPTIONS,
                                             nodata=nodata, align_grids=False,
                                             resamp_alg=resampling, CPUs=k, q=True).correct_shifts(),
                         n_cpus(n_cores, (target,)), log=log)
    os.replace(tmp, out)


def _read_journal(path):
    if not os.path.isfile(path):
        return {}
    with open(path, newline='', encoding='utf-8') as f:
        return {r['epoch']: r for r in csv.DictReader(f)}


def _write_journal(path, rows):
    with open(path + '.tmp', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=JOURNAL_FIELDS)
        w.writeheader()
        for r in sorted(rows.values(), key=lambda r: (r['date'], r['epoch'])):
            w.writerow({k: r.get(k, '') for k in JOURNAL_FIELDS})
    os.replace(path + '.tmp', path)


def _fmt(s):
    return f'{s / 60:.0f} min' if s < 5400 else f'{s / 3600:.1f} h'


def _chunks_of(mosaics, plan):
    """
    {epoch: chunk}: which mosaics share their geometry. `plan`: plan.csv of generate_mosaics(), or another CSV, or a
    list of rows (dicts), with a column `chunk` and one of: `file` (file name, with or without .tif), `epoch` (found
    in the file name, between separators: '20260112' or '20260112_droneA' in 'MBAL_20260112_droneA.tif' or
    '20260112_pred.tif'), `date` (YYYYMMDD, or YYYY-MM-DD: the date in the file name).
    """
    if not plan:
        return {}
    if isinstance(plan, str):
        if not os.path.isfile(plan):
            return {}
        with open(plan, newline='', encoding='utf-8-sig') as f:
            rows = list(csv.DictReader(f))
    else:
        rows = list(plan)
    if rows and 'chunk' not in rows[0]:
        raise ValueError(f'plan: a column "chunk" is needed (columns: {", ".join(rows[0])})')
    keys = [k for k in ('file', 'epoch', 'date') if rows and k in rows[0]]
    if rows and not keys:
        raise ValueError(f'plan: a column "file", "epoch" or "date" is needed with "chunk" (columns: {", ".join(rows[0])})')
    out = {}
    for d, e, p in mosaics:
        hit = None
        if 'file' in keys:
            names = {os.path.basename(p).lower(), e.lower()}
            hit = next((r for r in rows if str(r['file']).lower() in names
                        or os.path.splitext(str(r['file']))[0].lower() in names), None)
        if hit is None and 'epoch' in keys:
            hits = [r for r in rows if e == str(r['epoch']) or re.search(
                r'(?<![A-Za-z0-9])' + re.escape(str(r['epoch'])) + r'(?![A-Za-z0-9])', e)]
            hit = max(hits, key=lambda r: len(str(r['epoch']))) if hits else None
        if hit is None and 'date' in keys:
            hit = next((r for r in rows if str(r['date']).replace('-', '') == d), None)
        if hit is not None and str(hit['chunk']) not in ('', 'None', 'NA'):
            out[e] = str(hit['chunk'])
    return out


def align_series(mosaics_dir, out_dir, mode='fixed', reference=None, ref_resolution='auto',
                 min_ref_coverage=0.9, grid_res=None, window_size=None, max_shift=None, max_iter=100, n_cores=None,
                 min_points=10, resampling='cubic', overwrite=False, on_error='continue', epochs=None,
                 plan=None, share_by_chunk=True, max_candidates=None, max_memory_gb='auto', method='local',
                 window_pos=None, min_reliability=None, dem_dir=None, provenance=None, out_file=None,
                 vector_map=True, same_geometry=False):
    """
    Aligns all the dated mosaics of mosaics_dir; results in out_dir (same file names), with align_journal.csv,
    the tie points (tie_points/), the transformations (transforms/) and the grey references (_references/).
    mosaics_dir can also be one mosaic (a .tif file, a date in its name not needed); out_file: the path of the
    aligned file (default out_dir/<same name>), out_dir is then its folder.

    Mosaics of the same Time-SIFT chunk (plan.csv of generate_mosaics) have the same geometry: with share_by_chunk,
    the transformation is measured once per chunk and reference, on its mosaic covering the largest area (or the
    next ones, up to max_candidates, if it fails), then applied to the other mosaics of the chunk. plan: a CSV or a
    list of rows (see _chunks_of()); same_geometry: all the mosaics have the same geometry (one chunk, no plan).

    ref_resolution 'auto': the matching is done at the pixel size of the coarsest raster (reference or mosaic), and
    never finer than 0.5 m. window_size, max_shift (pixels at ref_resolution) and grid_res (pixels of each mosaic)
    default to fixed distances (DEFAULT_M), converted to pixels.
    dem_dir: folder of the elevation models of the mosaics (same file names): each is moved with the transformation
    of its orthomosaic, in out_dir/dem. The inputs are never modified: out_dir must not be mosaics_dir (or inside it).
    Returns the journal (list of dicts).
    """
    global N_CORES, MAX_MEMORY_GB, _LAST_CPUS
    N_CORES, MAX_MEMORY_GB, _LAST_CPUS = n_cores or 'auto', max_memory_gb, None
    t_start = time.time()
    if min_reliability is None:              # AROSICS: 60 % for the tie points (local); canobsR: 50 % (global)
        min_reliability = 60 if method == 'local' else 50
    single = os.path.isfile(mosaics_dir)
    if out_file:
        out_dir = os.path.dirname(os.path.abspath(out_file))
    if single:
        out_one = out_file or os.path.join(out_dir, os.path.basename(mosaics_dir))
        if _same_path(out_one, mosaics_dir):
            raise ValueError(f'The aligned file would replace the mosaic {mosaics_dir}: give another name or folder.')
    else:
        _check_not_inside(out_dir, mosaics_dir)
    if dem_dir:
        _check_not_inside(os.path.join(out_dir, 'dem'), dem_dir)
    os.makedirs(out_dir, exist_ok=True)
    gdal_log = _quiet_gdal_warnings(out_dir)
    from . import provenance as prov
    versions_txt = prov.text(provenance, arosics=True)
    def stamp(path, m, rec):
        """provenance of an aligned file in its metadata"""
        items = {'source': m[2], 'reference': rec.get('reference'), 'transform_from': rec.get('transform_from'),
                 'status': rec.get('status'), 'versions': versions_txt, 'parameters': params}
        items.update({k: rec.get(k) for k in QUALITY_FIELDS})
        prov.stamp(path, 'ALIGN', items, log, inherit_from=m[2])
    d_ref, d_pts, d_tr = (os.path.join(out_dir, x) for x in ('_references', 'tie_points', 'transforms'))
    for d in (d_ref, d_pts, d_tr):
        os.makedirs(d, exist_ok=True)
    f_journal = os.path.join(out_dir, 'align_journal.csv')
    jr = {} if overwrite else _read_journal(f_journal)
    if single:                                       # one mosaic: a date in its name is not needed
        name = os.path.basename(mosaics_dir)
        mosaics = [(date_of(name) or '', os.path.splitext(name)[0], os.path.abspath(mosaics_dir))]
    else:
        mosaics = list_rasters(mosaics_dir)
    if epochs and not single:
        mosaics = [m for m in mosaics if m[1] in set(epochs)]
    if not mosaics:
        raise ValueError(f'No mosaic with a date (YYYYMMDD) in its name in {mosaics_dir}')
    if method not in ('local', 'global'):
        raise ValueError("method must be 'local' or 'global'")
    if mode not in ('previous', 'fixed', 'nearest'):
        raise ValueError("mode must be 'previous', 'fixed' or 'nearest'")
    if mode in ('fixed', 'nearest') and not reference:
        raise ValueError(f"mode '{mode}' needs reference (a raster for 'fixed', a folder of dated rasters for 'nearest')")
    # coordinate system: one for all the mosaics; a reference in another one is reprojected (its grey version)
    srs_series = srs_of(mosaics[0][2])
    if srs_series is None:
        raise ValueError(f'{mosaics[0][2]} has no coordinate system')
    other = [m[1] for m in mosaics if not same_srs(srs_of(m[2]), srs_series)]
    if other:
        raise ValueError(f'The mosaics are not all in the same coordinate system ({srs_name(srs_series)} for '
                         f'{mosaics[0][1]}; other for: {", ".join(other[:5])}): align the mosaics of one system at a time')
    refs_to_check = [reference] if mode in ('fixed', 'previous') and reference else []
    if mode == 'nearest':
        refs_to_check = [r[2] for r in list_rasters(reference)]
    for r in refs_to_check:
        s_r = srs_of(r)
        if s_r is None:
            raise ValueError(f'The reference {r} has no coordinate system: define it (e.g. gdal_edit.py -a_srs) first')
        if not same_srs(s_r, srs_series):
            log(f'Reference {os.path.basename(r)} in {srs_name(s_r)}, mosaics in {srs_name(srs_series)}: its '
                f'{ref_resolution} m version is reprojected in {srs_name(srs_series)} (the reference itself is not modified)')
    log(f'Coordinate system of the mosaics: {srs_name(srs_series)}')

    # matching resolution, and the AROSICS parameters in pixels (defaults: fixed distances, see DEFAULT_M)
    wkt = srs_series.ExportToWkt()
    px_mosaic = {m[1]: pixel_size(m[2]) for m in mosaics}
    px_ref = {os.path.basename(r): pixel_size(r, None if same_srs(srs_of(r), srs_series) else wkt)
              for r in refs_to_check}
    coarsest = max([(v, k) for k, v in px_ref.items()] + [(v, k) for k, v in px_mosaic.items()])
    if ref_resolution in (None, 'auto'):
        ref_resolution = round(max(MIN_REF_RESOLUTION, coarsest[0]), 4)
        why = (f'pixel of {coarsest[1]}, the coarsest raster' if coarsest[0] > MIN_REF_RESOLUTION
               else f'reference and mosaics finer: aggregated to {MIN_REF_RESOLUTION} m')
        log(f'Matching resolution: {ref_resolution} m ({why})')
    else:
        ref_resolution = float(ref_resolution)
        log(f'Matching resolution: {ref_resolution} m (ref_resolution)'
            + (f'; finer than the pixel of {coarsest[1]} ({coarsest[0]:.3g} m): no detail gained, slower'
               if ref_resolution < coarsest[0] * 0.99 else ''))
    if window_size is None:
        window_size = _px(DEFAULT_M['window_global' if method == 'global' else 'window_local'], ref_resolution)
    if max_shift is None:
        max_shift = _px(DEFAULT_M['max_shift'], ref_resolution)
    window_size, max_shift = int(window_size), int(max_shift)
    if max_candidates is None:                  # global: seconds per try, every mosaic of a chunk can be tried
        max_candidates = 3 if method == 'local' else 10 ** 6
    tol_m = max(1.0, 2 * ref_resolution)        # two measures of the same geometry agree within this (m)
    grid_of = (lambda m: int(grid_res)) if grid_res else (lambda m: _px(DEFAULT_M['grid'], px_mosaic[m[1]]))  # noqa: E731
    what = f'AROSICS: window_size {_m(window_size, ref_resolution)}, max_shift {_m(max_shift, ref_resolution)}'
    if method == 'local':
        sizes = sorted({px_mosaic[m[1]] for m in mosaics})
        if grid_res:
            what += f', grid_res {int(grid_res)} px of the mosaics' + (
                f' = {int(grid_res) * sizes[0]:.0f} m' if len(sizes) == 1 else '')
        else:
            what += (f', a tie point every {DEFAULT_M["grid"]:.0f} m (grid_res '
                     + (f'{grid_of(mosaics[0])} px of {sizes[0]:.3g} m)' if len(sizes) == 1 else 'in pixels of each mosaic)'))
        what += f', min_reliability {min_reliability} % per tie point'
    else:
        what += f', min_reliability {min_reliability} %' + (f', window at {tuple(window_pos)}' if window_pos else '')
    log(what)
    params = {'method': method, 'mode': mode, 'ref_resolution': ref_resolution, 'max_shift': max_shift,
              'max_iter': max_iter, 'resampling': resampling}
    params.update({'grid_res': grid_res or f'{DEFAULT_M["grid"]:.0f} m', 'window_size': window_size,
                   'min_points': min_points, 'min_reliability': min_reliability} if method == 'local'
                  else {'window_size': window_size, 'window_pos': window_pos, 'min_reliability': min_reliability})
    out_of = lambda m: out_one if single else os.path.join(out_dir, os.path.basename(m[2]))   # noqa: E731
    by_epoch = {m[1]: m for m in mosaics}
    # disk: each aligned mosaic is about the size of its source (LZW), plus 10 % margin and the small references
    from .resources import disk_free_gb
    todo_bytes = sum(os.path.getsize(m[2]) for m in mosaics
                     if not (jr.get(m[1], {}).get('status') in ('done', 'anchor') and os.path.isfile(out_of(m))))
    need_gb, free_gb = todo_bytes * 1.1 / 1e9 + 1, disk_free_gb([out_dir])[out_dir]
    if free_gb is not None and free_gb < need_gb:
        raise RuntimeError(f'not enough free space on the disk of {out_dir}: {free_gb:.1f} GB free, about '
                           f'{need_gb:.0f} GB needed for the aligned mosaics. Free some space, or give an out_dir on '
                           f'another disk.')
    finished = lambda e: (jr.get(e, {}).get('status') in ('done', 'anchor')   # noqa: E731
                          and os.path.isfile(jr[e].get('file', ''))
                          and (e not in by_epoch or _same_path(jr[e]['file'], out_of(by_epoch[e])))
                          and (jr[e].get('method') or 'local') == method      # other method: aligned again
                          and (jr[e].get('chunk') or '') == chunk.get(e, ''))  # other grouping: aligned again

    def grey(path, tag):
        """grey ref_resolution version of a raster (cached); returns (path, hectares)."""
        # '_v2': grey versions made since the no-data value NaN of the mosaics is ignored (before, the white
        # background of these mosaics could be taken for data): the older ones are not used
        g = os.path.join(d_ref, f'{tag}_{ref_resolution}m_v2.tif')
        if (not os.path.isfile(g) or os.path.getmtime(g) < os.path.getmtime(path)
                or not same_srs(srs_of(g), srs_series)):
            try:
                ha = grey_reference(path, g, ref_resolution,
                                    None if same_srs(srs_of(path), srs_series) else srs_series.ExportToWkt())
            except RuntimeError as e:
                raise _write_error(e, g) from e
        else:
            from osgeo import gdal
            ds = gdal.Open(g)
            a = ds.GetRasterBand(1).ReadAsArray()
            nd = nodata_of(ds.GetRasterBand(1))
            ha = float((a != nd).sum()) * ref_resolution ** 2 / 1e4
        return g, ha

    refs = []
    if mode == 'nearest':
        refs = list_rasters(reference)
        if not refs:
            raise ValueError(f'No raster with a date (YYYYMMDD) in its name in {reference}')
        log(f'{len(refs)} dated references in {reference} ({refs[0][0]} to {refs[-1][0]})')

    def ref_of(m):
        """reference raster of a mosaic in modes fixed and nearest."""
        if mode == 'fixed':
            return reference
        return min(refs, key=lambda r: (abs(_days(r[0], m[0])), _days(r[0], m[0]) < 0))[2]   # tie: the one before

    # units: mosaics sharing one transformation (same chunk and same reference), or single mosaics
    if same_geometry and not single:
        chunk = {m[1]: 'same_geometry' for m in mosaics}
        log(f'same_geometry: the {len(mosaics)} mosaics have the same geometry (one Time-SIFT chunk): one '
            'transformation' + (' per reference' if mode == 'nearest' else '') + ', applied to all, measured on '
            + (f'up to {GROUP_MEASURES} mosaics (median shift)' if method == 'global'
               else 'the largest mosaic (or the next ones if it fails)') + '.')
    else:
        chunk = _chunks_of(mosaics, plan) if share_by_chunk else {}
        if chunk:
            alone = len(mosaics) - len(chunk)
            log(f'Plan {plan if isinstance(plan, str) else "(table)"}: {len(set(chunk.values()))} chunks. The '
                f'transformation is measured once per chunk' + (' and reference' if mode != 'previous' else '')
                + ', then applied to the other mosaics of the chunk'
                + (f'; {alone} mosaic(s) not in the plan, measured one by one.' if alone else '.'))
    units = {}
    for m in mosaics:
        key = (chunk.get(m[1], 'mosaic_' + m[1]), ref_of(m) if mode != 'previous' else '')
        units.setdefault(key, []).append(m)

    # coverage (choice of the mosaic measured in each unit; mode previous: references covering enough of the site)
    cover = {}
    if mode == 'previous' or any(len(u) > 1 for u in units.values()):
        log(f'Coverage of the {len(mosaics)} mosaics ({ref_resolution} m versions for the matching, cached in {d_ref}: '
            f'grey for RGB rasters, band 1 for single-band rasters such as a lidar model)...')
        for d, e, p in mosaics:
            cover[e] = grey(p, 'mosaic_' + e)[1]
    cmax = max(cover.values()) if cover else 0
    if mode == 'previous':
        log(f'  largest mosaic: {cmax:.1f} ha; a reference must cover at least {min_ref_coverage * cmax:.1f} ha')
    for u in units.values():                       # candidates to measure: largest coverage first, then date
        u.sort(key=lambda m: (-cover.get(m[1], 0), m[0], m[1]))
    order = sorted(units, key=lambda k: (units[k][0][0], units[k][0][1]))   # by date of the measured mosaic

    n_todo = sum(not finished(m[1]) for m in mosaics)
    log(f'{len(mosaics) - n_todo}/{len(mosaics)} mosaics already aligned; {n_todo} to align ({method}, mode {mode}, '
        f'{len(units)} transformation(s))')
    k, durations = 0, []
    unit_tr = {}                                    # epoch -> file of the transformation of its unit
    measured = {}                                   # unit -> (epoch measured, aligned file) for mode previous

    for key in order:
        u = units[key]
        f_tr = os.path.join(d_tr, re.sub(r'[^A-Za-z0-9_.-]', '_', '_'.join(x for x in key if x) or key[0])
                            + ('_global' if method == 'global' else '') + '.json')
        for m in u:
            unit_tr[m[1]] = f_tr
        done_rep = next((m for m in u if finished(m[1]) and jr[m[1]].get('transform_from') == m[1]), None)
        if done_rep:
            measured[key] = (done_rep[1], out_of(done_rep), jr[done_rep[1]]['status'])
        if all(finished(m[1]) for m in u):
            continue
        t0 = time.time()
        transform, rec_rep, ref_name = None, None, ''
        # 1. transformation of the unit: already measured, identity (anchor) or measured now
        if done_rep and (jr[done_rep[1]]['status'] == 'anchor' or os.path.isfile(f_tr)):
            if jr[done_rep[1]]['status'] != 'anchor':
                import json
                with open(f_tr, encoding='utf-8') as f:
                    transform = json.load(f)
            ref_name = jr[done_rep[1]].get('reference', '')
        else:
            if mode == 'previous':
                prev = [measured[o] for o in order[:order.index(key)] if o in measured]
                good = [x for x in prev if cover.get(x[0], 0) >= min_ref_coverage * cmax]
                if prev and not good:
                    log(f'WARNING: no aligned mosaic before covers {min_ref_coverage:.0%} of the site: the last one is used')
                ref_path = (good or prev)[-1][1] if prev else reference
                ref_name = ((good or prev)[-1][0] + ' (aligned)') if prev else (os.path.basename(reference) if reference else '')
            else:
                ref_path = key[1]
                ref_name = os.path.basename(ref_path)
            if mode == 'previous' and not ref_path:
                rep = u[0]
                for m in u:                              # anchor of the series: the whole unit is kept as it is
                    shutil.copy2(m[2], out_of(m))
                    jr[m[1]] = {'epoch': m[1], 'date': m[0], 'chunk': chunk.get(m[1], ''), 'file': out_of(m),
                                'reference': '', 'transform_from': rep[1], 'method': method, 'status': 'anchor',
                                'coverage_ha': cover.get(m[1], ''), 'seconds': 0,
                                'message': 'anchor of the series, not moved', 'versions': versions_txt}
                    stamp(out_of(m), m, jr[m[1]])
                k += len(u)
                log(f'[{k}/{n_todo}] {rep[1]}' + (f' and the {len(u) - 1} other mosaics of {key[0]}' if len(u) > 1 else '')
                    + ': anchor of the series (copied as they are)')
                measured[key] = (rep[1], out_of(rep), 'anchor')
                _write_journal(f_journal, jr)
                continue
            if ref_path.startswith(out_dir):
                tag = 'aligned_' + os.path.splitext(os.path.basename(ref_path))[0]
            else:
                tag = 'ref_' + re.sub(r'[^A-Za-z0-9_-]', '_', os.path.splitext(os.path.basename(ref_path))[0])
            g, _ = grey(ref_path, tag)
            errors = []
            group = len(u) > 1
            if group:
                log(f'[{k + 1}/{n_todo}] {_group_name(key[0])} ({len(u)} mosaics, same geometry) -> reference '
                    f'{ref_name}: one transformation, measured on '
                    + (f'up to {GROUP_MEASURES} of them (median) ...' if method == 'global' else 'one of them ...'))
            if group and method == 'global':
                was_done = {m[1] for m in u if finished(m[1])}
                transform, k = _measure_group_global(u, g, ref_name, key, chunk, cover, out_of, f_tr, jr, k, n_todo,
                                                      was_done,
                                                      errors, dict(window_size=window_size, window_pos=window_pos,
                                                                   max_shift=max_shift, max_iter=max_iter,
                                                                   n_cores=n_cores, min_reliability=min_reliability),
                                                      max_candidates, tol_m, method, versions_txt, stamp)
                if transform is not None:
                    rep_m = next(m for m in u if jr.get(m[1], {}).get('transform_from') == m[1])
                    measured[key] = (rep_m[1], out_of(rep_m), 'done')
                    _write_journal(f_journal, jr)
            for m in ([] if group and method == 'global' else u[:max(1, max_candidates)]):
                log(f'    measured on {m[1]} ...' if group else f'[{k + 1}/{n_todo}] {m[1]} -> reference {ref_name} ...')
                tm = time.time()
                try:
                    if method == 'global':
                        stats, transform = coregister_global(g, m[2], out_of(m), window_size=window_size,
                                                             window_pos=window_pos, max_shift=max_shift,
                                                             max_iter=max_iter, n_cores=n_cores,
                                                             min_reliability=min_reliability)
                    else:
                        stats, transform = coregister(g, m[2], out_of(m), grid_res=grid_of(m), window_size=window_size,
                                                      max_shift=max_shift, max_iter=max_iter, n_cores=n_cores,
                                                      min_points=min_points, resampling=resampling,
                                                      points_csv=os.path.join(d_pts, m[1] + '.csv'),
                                                      min_reliability=min_reliability,
                                                      vector_map=os.path.join(d_pts, m[1] + '_vector_map.jpeg')
                                                      if vector_map else None)
                except KeyboardInterrupt:
                    raise
                except Exception as ex:  # noqa: BLE001 - next candidate, then recorded in the journal
                    why = (str(ex) if type(ex) is RuntimeError else f'{type(ex).__name__}: {ex}').replace('\n', ' ')
                    errors.append(f'{m[1]}: {why}' if group else why)
                    if group:
                        more = len(errors) < min(len(u), max(1, max_candidates))
                        log(f'    not measured on {m[1]}: {why}' + ('; next mosaic of the group' if more else ''))
                    if os.path.isfile(out_of(m) + '.tmp.tif'):
                        os.remove(out_of(m) + '.tmp.tif')
                    continue
                import json
                with open(f_tr, 'w', encoding='utf-8') as f:
                    json.dump(transform, f)
                rec_rep = {'epoch': m[1], 'date': m[0], 'chunk': chunk.get(m[1], ''), 'file': out_of(m),
                           'reference': ref_name, 'transform_from': m[1], 'method': method, 'status': 'done',
                           'coverage_ha': cover.get(m[1], ''), 'seconds': round(time.time() - tm), 'message': '',
                           'versions': versions_txt}
                rec_rep.update(stats)
                stamp(out_of(m), m, rec_rep)
                jr[m[1]] = rec_rep
                k += 1
                measured[key] = (m[1], out_of(m), 'done')
                what = (f'global shift (reliability {stats["reliability"]} %)' if method == 'global'
                        else f'{stats["n_points"]} tie points, median shift')
                log(f'[{k}/{n_todo}] {m[1]}: aligned, {what} ({stats["shift_x_m"]}, {stats["shift_y_m"]}) m, '
                    f'{time.time() - tm:.0f} s')
                _write_journal(f_journal, jr)
                break
            if transform is None:
                for m in u:
                    if not finished(m[1]):
                        k += 1
                        jr[m[1]] = {'epoch': m[1], 'date': m[0], 'chunk': chunk.get(m[1], ''), 'file': out_of(m),
                                    'reference': ref_name, 'transform_from': '', 'method': method, 'status': 'failed',
                                    'coverage_ha': cover.get(m[1], ''), 'seconds': round(time.time() - t0),
                                    'message': ' | '.join(errors), 'versions': versions_txt}
                n_failed = sum(not finished(m[1]) for m in u)
                if group:
                    log(f'[{k}/{n_todo}] {_group_name(key[0])}: NOT aligned ({n_failed} mosaics): no mosaic of the '
                        f'group could be measured ({len(errors)} tried)')
                else:
                    log(f'[{k}/{n_todo}] {u[0][1]}: NOT aligned: {errors[0]}')
                _write_journal(f_journal, jr)
                if on_error == 'stop':
                    raise RuntimeError(' | '.join(errors))
                continue
            done_rep = next(m for m in u if jr.get(m[1], {}).get('transform_from') == m[1])
        # 2. the other mosaics of the unit: same transformation
        for m in u:
            if finished(m[1]):
                continue
            tm = time.time()
            rec = {'epoch': m[1], 'date': m[0], 'chunk': chunk.get(m[1], ''), 'file': out_of(m), 'reference': ref_name,
                   'transform_from': done_rep[1], 'method': method, 'coverage_ha': cover.get(m[1], ''),
                   'versions': versions_txt}
            try:
                if transform is None:                  # anchor unit
                    shutil.copy2(m[2], out_of(m))
                    rec.update(status='anchor', message='same chunk as the anchor, not moved')
                else:
                    apply_transform(transform, m[2], out_of(m), n_cores=n_cores, resampling=resampling)
                    if transform.get('type') == 'global':          # the shift applied (not measured on this mosaic)
                        dx, dy = transform['x_shift_map'], transform['y_shift_map']
                        rec.update(shift_x_m=round(dx, 3), shift_y_m=round(dy, 3),
                                   shift_max_m=round((dx ** 2 + dy ** 2) ** 0.5, 3))
                    rec.update(status='done', message=('shift of the group (same geometry)' if transform.get('measures')
                                                       else f'transformation of {done_rep[1]} (same geometry)'))
                stamp(out_of(m), m, rec)
            except KeyboardInterrupt:
                raise
            except Exception as ex:  # noqa: BLE001 - recorded in the journal
                rec.update(status='failed', message=f'{type(ex).__name__}: {ex}'.replace('\n', ' '))
                if on_error == 'stop':
                    jr[m[1]] = rec
                    _write_journal(f_journal, jr)
                    raise
            rec['seconds'] = round(time.time() - tm)
            jr[m[1]] = rec
            k += 1
            log(f'[{k}/{n_todo}] {m[1]}: '
                + ('aligned, ' if rec['status'] == 'done' else rec['status'].replace('failed', 'NOT aligned') + ', ')
                + f'{rec["message"]} ({rec["seconds"]} s)')
            _write_journal(f_journal, jr)
        durations.append((time.time() - t0) / len(u))
        left = (n_todo - k) * sum(durations) / len(durations)
        if left >= 60:
            log(f'    remaining about {_fmt(left)}')

    if dem_dir:
        _align_dems(mosaics, jr, dem_dir, out_dir, unit_tr, n_cores, versions_txt, params)
        _write_journal(f_journal, jr)

    rows = [{f: jr[m[1]].get(f, '') for f in JOURNAL_FIELDS} for m in mosaics if m[1] in jr]
    _summarise_gdal_warnings(gdal_log)
    _summary(rows, len(mosaics), method=method, mode=mode, ref_resolution=ref_resolution, window_size=window_size,
             max_shift=max_shift, min_reliability=min_reliability, shared=bool(chunk), out_dir=out_one if single
             else out_dir, f_journal=f_journal, seconds=time.time() - t_start)
    return rows


GROUP_MEASURES = 5                                # global: measures per group of mosaics with the same geometry


def _measure_group_global(u, g, ref_name, key, chunk, cover, out_of, f_tr, jr, k, n_todo, was_done, errors, kw,
                          max_candidates, tol_m, method, versions_txt, stamp):
    """
    Global method, mosaics with the same geometry: the shift is measured on up to GROUP_MEASURES mosaics (largest
    first; at most max_candidates tries), the median shift is applied to them, and the measures that differ from it
    by more than tol_m are flagged (a mosaic of another geometry?). Returns (transformation or None, k).
    """
    import json
    import statistics
    ok = []
    for m in u[:max(1, max_candidates)]:
        if len(ok) >= GROUP_MEASURES:
            break
        tm = time.time()
        try:
            stats, tr = coregister_global(g, m[2], None, **kw)
        except KeyboardInterrupt:
            raise
        except Exception as ex:  # noqa: BLE001 - next mosaic of the group
            why = (str(ex) if type(ex) is RuntimeError else f'{type(ex).__name__}: {ex}').replace('\n', ' ')
            errors.append(f'{m[1]}: {why}')
            log(f'    {m[1]}: not measured: {why}')
            continue
        ok.append((m, stats, tr, time.time() - tm))
        log(f'    {m[1]}: ({stats["shift_x_m"]}, {stats["shift_y_m"]}) m, reliability {stats["reliability"]} %')
    if not ok:
        return None, k
    dx = statistics.median(t['x_shift_map'] for _, _, t, _ in ok)
    dy = statistics.median(t['y_shift_map'] for _, _, t, _ in ok)
    dist = {m[1]: ((t['x_shift_map'] - dx) ** 2 + (t['y_shift_map'] - dy) ** 2) ** 0.5 for m, _, t, _ in ok}
    rep_m = min(ok, key=lambda o: dist[o[0][1]])[0]
    odd = [m[1] for m, _, _, _ in ok if dist[m[1]] > tol_m]
    transform = {'type': 'global', 'x_shift_map': dx, 'y_shift_map': dy, 'measures': len(ok)}
    with open(f_tr, 'w', encoding='utf-8') as f:
        json.dump(transform, f)
    log(f'    shift of the group: ({dx:.3f}, {dy:.3f}) m, ' + (f'median of {len(ok)} measures' if len(ok) > 1
                                                             else 'one measure')
        + (f'; {len(odd)} measure(s) differ by more than {tol_m:.1f} m: {", ".join(odd)}: CHECK that they have the '
           f'same geometry (journal, column message)' if odd else (', all within %.1f m' % tol_m if len(ok) > 1 else '')))
    for m, stats, tr, sec in ok:
        _shift_copy(m[2], out_of(m), dx, dy)
        own = f'own measure ({stats["shift_x_m"]}, {stats["shift_y_m"]}) m'
        msg = (f'CHECK: {own} differs by {dist[m[1]]:.2f} m from the shift of the group (same geometry?)'
               if m[1] in odd else f'{own}; shift of the group: ' + (f'median of {len(ok)} measures' if len(ok) > 1
                                                                     else 'this measure'))
        rec = {'epoch': m[1], 'date': m[0], 'chunk': chunk.get(m[1], ''), 'file': out_of(m), 'reference': ref_name,
               'transform_from': rep_m[1], 'method': method, 'status': 'done', 'coverage_ha': cover.get(m[1], ''),
               'seconds': round(sec), 'message': msg, 'versions': versions_txt}
        rec.update(stats)
        rec.update(shift_x_m=round(dx, 3), shift_y_m=round(dy, 3), shift_max_m=round((dx ** 2 + dy ** 2) ** 0.5, 3))
        stamp(out_of(m), m, rec)
        jr[m[1]] = rec
        k += 0 if m[1] in was_done else 1
        log(f'[{k}/{n_todo}] {m[1]}: aligned, shift of the group' + (' (CHECK)' if m[1] in odd else ''))
    return transform, k


def _group_name(key):
    """name of a group of mosaics sharing one transformation, for the log."""
    return 'all the mosaics' if key == 'same_geometry' else f'chunk {key}'


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _shift_groups(measured, tol):
    """
    Largest set of measured shifts that agree (each within `tol` metres of their median): [(epoch, dx, dy)].
    measured: [(epoch, dx, dy)].
    """
    best = []
    for e0, x0, y0 in measured:
        near = [(e, x, y) for e, x, y in measured if ((x - x0) ** 2 + (y - y0) ** 2) ** 0.5 <= tol]
        if len(near) > len(best):
            best = near
    return best


def _summary(rows, n_mosaics, method, mode, ref_resolution, window_size, max_shift, min_reliability, shared, out_dir,
             f_journal, seconds):
    """Table of the result of each mosaic, then what to do about the mosaics not aligned."""
    rule = '=' * 100
    by = {r['epoch']: r for r in rows}
    failed = [r for r in rows if r['status'] == 'failed']
    ok = [r for r in rows if r['status'] in ('done', 'anchor')]
    w = max([len(r['epoch']) for r in rows] + [6])
    lines = [rule, f'SUMMARY: {len(ok)} of {n_mosaics} mosaics aligned'
             + (f', {len(failed)} NOT aligned' if failed else '') + f' (method {method}, mode {mode}; '
             f'{_fmt(seconds)} for this run)', '',
             f'  {"mosaic":<{w}}  {"result":<12}  {"shift x, y (m)":>16}  {"quality":<18}  note']
    for r in rows:
        src = by.get(r.get('transform_from') or '', r)
        dx, dy = _num(r.get('shift_x_m')), _num(r.get('shift_y_m'))
        if dx is None or dy is None:                 # local: the transformation of another mosaic, its median shift
            dx, dy = _num(src.get('shift_x_m')), _num(src.get('shift_y_m'))
        shift = f'{dx:.2f}, {dy:.2f}' if dx is not None and dy is not None else ''
        msg = r.get('message') or ''
        own = bool(r.get('reliability') not in ('', None) or r.get('n_points') not in ('', None))  # measured itself
        if r['status'] == 'failed':
            res, shift, q, note = 'NOT aligned', '', '', msg
        elif r['status'] == 'anchor':
            res, q, note = 'anchor', '', 'not moved'
        else:
            res = 'CHECK' if msg.startswith('CHECK') else 'aligned'
            rel, npts = _num(r.get('reliability')), _num(r.get('n_points'))
            q = (f'{npts:.0f} points' if npts is not None else '') + (', ' if npts is not None and rel else '') + (
                f'reliability {rel:.0f} %' if rel is not None else '')
            if not own:
                note = msg or f'transformation of {src["epoch"]} (same geometry)'
            else:
                note = msg
        if len(note) > 110:
            note = note[:107] + '...'
        lines.append(f'  {r["epoch"]:<{w}}  {res:<12}  {shift:>16}  {q:<18}  {note}'.rstrip())
    lines.append('')
    check = [r['epoch'] for r in ok if (r.get('message') or '').startswith('CHECK')]
    if check:
        lines.append(f'CHECK: {len(check)} mosaic(s) whose own measure differs from the shift of their group: '
                     + ', '.join(check) + '. They received the shift of the group; if they do not have the same '
                     'geometry (another chunk, another drone), align them apart (plan, or epochs).')
    if ok:
        lines.append(f'Aligned mosaics: {out_dir}')
    if failed:
        lines.append(f'The {len(failed)} mosaic(s) NOT aligned are not in this folder: the next steps (aggregate_mosaics()) '
                     f'will not have them.')
        # several mosaics measured with the same shift: probably the same geometry (one chunk)
        measured = [(r['epoch'], _num(r['shift_x_m']), _num(r['shift_y_m'])) for r in ok
                    if r['status'] == 'done' and r.get('transform_from') == r['epoch']
                    and _num(r['shift_x_m']) is not None]
        same = _shift_groups(measured, max(1.0, 2 * ref_resolution))
        if not shared and len(same) >= 2:
            mx = sorted(x for _, x, _ in same)[len(same) // 2]
            my = sorted(y for _, _, y in same)[len(same) // 2]
            lines += ['',
                      f'{len(same)} of the {len(measured)} mosaics measured have the same shift, about ({mx:.2f}, {my:.2f}) m: '
                      + ', '.join(e for e, _, _ in same) + '.',
                      'If the mosaics come from the same Time-SIFT chunk (same geometry), the mosaics not aligned need '
                      'this shift too:',
                      '  run again with same_geometry = TRUE (all the mosaics of the folder: one chunk), or plan = '
                      'data.frame(date, chunk) (several chunks):',
                      '  one shift per chunk, measured on the mosaics where it succeeds, is applied to all its mosaics '
                      '(the mosaics of a chunk are all aligned again).']
        tips = [f'larger matching windows: window_size (now {_m(window_size, ref_resolution)})']
        if method == 'global':
            tips += ['window_pos = c(x, y): the centre of the window on a zone with contrast (default: centre of the overlap)',
                     f'min_reliability lower than {min_reliability} %, with a small max_shift (now '
                     f'{_m(max_shift, ref_resolution)}) to reject far false matches: check the shifts found',
                     'method = "local"']
        else:
            tips += [f'min_reliability lower than {min_reliability} % (e.g. 30), with a small max_shift (now '
                     f'{_m(max_shift, ref_resolution)})', 'method = "global" if the mosaics are only offset']
        if mode == 'fixed':
            tips.append('mode = "previous": each date on the one before (closer season)')
        lines += ['', 'Other options for the mosaics not aligned (?align_mosaics; journal column message: the cause):']
        lines += [f'  - {t}' for t in tips]
        lines.append('Running the same command again retries only the mosaics not aligned.')
    lines += [f'Journal: {f_journal}', rule]
    log('\n'.join(lines))


def _quiet_gdal_warnings(out_dir):
    """
    The warnings of GDAL (printed by AROSICS and its processes, e.g. hundreds of 'Value 255 in the source dataset
    has been changed to 254 ...') go to out_dir/logs/gdal_warnings.log instead of the console; the errors still
    stop the step. CPL_LOG is read by GDAL at its first message, in this process and in the processes of AROSICS,
    which inherit the environment. Returns the path of the file.
    """
    d = os.path.join(out_dir, 'logs')
    os.makedirs(d, exist_ok=True)
    f = os.path.join(d, 'gdal_warnings.log')
    open(f, 'w').close()                         # the warnings of this run only
    for k, v in (('CPL_LOG', f), ('CPL_LOG_APPEND', 'YES')):
        os.environ[k] = v
        try:
            from osgeo import gdal
            gdal.SetConfigOption(k, v)
        except Exception:  # noqa: BLE001 - only the console is less quiet
            pass
    return f


def _summarise_gdal_warnings(path):
    """One line instead of the GDAL warnings of this run (written in `path`)."""
    try:
        with open(path, encoding='utf-8', errors='replace') as fh:
            lines = [x for x in fh if x.strip()]
    except OSError:
        return
    if not lines:
        return
    n254 = sum('changed to 254' in x for x in lines)
    msg = f'GDAL: {len(lines)} warning(s) in {path}'
    if n254:
        msg += (f' ({n254} "Value 255 ... changed to 254": white pixels (255) of the mosaic set to 254, so that 255 '
                f'stays the no-data background; no effect on the alignment)')
    log(msg)

def _same_path(a, b):
    return os.path.normcase(os.path.realpath(a)) == os.path.normcase(os.path.realpath(b))


def _check_not_inside(out, src):
    """The inputs are never overwritten: out must not be src, nor a folder inside it."""
    o, i = os.path.normcase(os.path.realpath(out)), os.path.normcase(os.path.realpath(src))
    if o == i or o.startswith(i.rstrip(os.sep) + os.sep):
        raise ValueError(f'The output folder {out} is the folder of the inputs ({src}) or inside it: the outputs would '
                         f'replace the inputs. Give another output folder.')


def _align_dems(mosaics, jr, dem_dir, out_dir, unit_tr, n_cores, versions_txt, params):
    """
    Elevation model of each aligned mosaic (same file name in dem_dir) moved with the transformation of its
    orthomosaic (same date, same geometry), in out_dir/dem; resampled bilinearly (local method). Column 'dem' of the
    journal: done, no elevation model, failed: <error>. Redone when the orthomosaic was aligned again.
    """
    import json
    from . import provenance as prov
    d_out = os.path.join(out_dir, 'dem')
    os.makedirs(d_out, exist_ok=True)
    todo = [m for m in mosaics if jr.get(m[1], {}).get('status') in ('done', 'anchor')]
    log(f'Elevation models ({dem_dir}): moved like their orthomosaic -> {d_out}')
    n_done = 0
    for m in todo:
        rec = jr[m[1]]
        src = os.path.join(dem_dir, os.path.basename(m[2]))
        out = os.path.join(d_out, os.path.basename(rec.get('file') or m[2]))     # name of the aligned mosaic
        if not os.path.isfile(src):
            rec['dem'] = 'no elevation model'
            continue
        if (rec.get('dem') == 'done' and os.path.isfile(out) and os.path.isfile(rec.get('file', ''))
                and os.path.getmtime(out) >= os.path.getmtime(rec['file'])):
            continue
        tm = time.time()
        try:
            if rec['status'] == 'anchor':
                shutil.copy2(src, out)
            else:
                with open(unit_tr[m[1]], encoding='utf-8') as f:
                    transform = json.load(f)
                apply_transform(transform, src, out, n_cores=n_cores, resampling='bilinear')
            rec['dem'] = 'done'
            prov.stamp(out, 'ALIGN', {'source': src, 'transform_from': rec.get('transform_from'),
                                      'reference': rec.get('reference'), 'status': rec['status'],
                                      'versions': versions_txt, 'parameters': params,
                                      'note': 'elevation model moved with the transformation of its orthomosaic'},
                       log, inherit_from=src)
            n_done += 1
            log(f'    {m[1]}: elevation model {"copied (anchor)" if rec["status"] == "anchor" else "moved"} '
                f'({time.time() - tm:.0f} s)')
        except KeyboardInterrupt:
            raise
        except Exception as ex:  # noqa: BLE001 - recorded in the journal, next one
            rec['dem'] = f'failed: {type(ex).__name__}: {ex}'.replace('\n', ' ')
            log(f'    {m[1]}: elevation model FAILED: {rec["dem"]}')
            if os.path.isfile(out + '.tmp.tif'):
                os.remove(out + '.tmp.tif')
    n_no = sum(jr[m[1]].get('dem') == 'no elevation model' for m in todo)
    log(f'Elevation models: {n_done} moved in this run' + (f', {n_no} mosaic(s) without elevation model' if n_no else ''))


def _days(a, b):
    """b - a in days (dates YYYYMMDD)."""
    import datetime
    da = datetime.date(int(a[:4]), int(a[4:6]), int(a[6:8]))
    db = datetime.date(int(b[:4]), int(b[4:6]), int(b[6:8]))
    return (db - da).days
