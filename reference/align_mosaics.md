# Co-register a series of orthomosaics

Aligns each orthomosaic of `mosaics_dir` on a reference with
[AROSICS](https://github.com/GFZ/arosics), and writes the aligned
mosaics in `out_dir`, with the same file names. Mosaics are dated by the
`YYYYMMDD` of their file name (as made by
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md)).

Two choices: **how** the mosaics are corrected (`method`) and **on
what** (`mode`).

`method`:

- `"local"` (default): shifts measured on a grid of tie points (every
  `grid_res` pixels), then the mosaic is warped so that each zone gets
  its own correction. Corrects deformations that vary across the site:
  tilt, a bowl shape, or parts of the area placed by GPS when the SfM of
  a chunk split. The mosaic is resampled. Needs texture over the whole
  site (at least `min_points` valid tie points).

- `"global"`: one X/Y shift for the whole mosaic, measured in a single
  matching window (`window_size` pixels of the reference, at
  `window_pos` or at the centre of the overlap). Only the position of
  the mosaic changes: it is not resampled and cannot be distorted.
  Enough when the mosaics are only offset (e.g. GPS of the drone);
  faster and more robust when the site has little texture, but leaves
  the deformations as they are.

Run again with the other `method`, the mosaics are aligned again; to
compare both, give two `out_dir`.

**A reference is needed**: the drone mosaics are placed by the GPS of
the drone (decimetres to metres), and are aligned on a well
georeferenced raster: a lidar model (surface model, canopy height model,
intensity), an orthophoto with ground control points... Three modes
(`mode`):

- `"fixed"` (default): all the mosaics on **one reference raster**
  (`reference`): an RGB mosaic, or a single-band raster (e.g. a lidar
  model). The errors cannot accumulate along the series;

- `"previous"`: the first mosaic is aligned on `reference`, then each
  mosaic on the **last mosaic already aligned** before it in time that
  covers at least `min_ref_coverage` (90 %) of the largest mosaic
  (partial flights are not used as references): each date is compared
  with a recent one (similar vegetation and light). Without `reference`,
  the first mosaic is the anchor of the series and is not moved: the
  series is consistent, but placed by the GPS of its first date;

- `"nearest"`: `reference` is a **folder of dated rasters** (`YYYYMMDD`
  in the file names): each mosaic is aligned on the closest one in time,
  before or after (the one before if two are as close).

The matching is done at a coarse resolution (`ref_resolution`,
`"auto"`): 0.5 m when the reference and the mosaics are finer (e.g. 5
cm: the result is practically the same, many times faster), otherwise
the pixel size of the coarsest of them (e.g. 0.7 m: never finer than the
rasters). The reference is aggregated to it. An RGB reference (or
mosaic) is converted to grey (mean of the RGB bands; white background =
no data); a single-band reference, such as a lidar model or a map of
predictions, keeps its values (band 1, only aggregated). AROSICS matches
the grey level of the mosaic with this band: with a lidar surface model,
the shapes of the crowns.

The log ends with a **summary**: one line per mosaic (aligned, NOT
aligned, or CHECK, with its shift), then what to do about the mosaics
not aligned.

Like
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md),
it can be stopped and run again: `out_dir/align_journal.csv` records
each mosaic as soon as it is aligned (reference, number of tie points,
median shift), and the failed mosaics are retried. The tie points of
each mosaic measured are saved in `out_dir/tie_points/` (CSV, and with
the local method a JPEG map of the shifts, `<mosaic>_vector_map.jpeg`)
and the grey references in `out_dir/_references/`.

The mosaics of `mosaics_dir` and the reference are only read, never
modified: `out_dir` must be another folder (not `mosaics_dir`, nor a
folder inside it). A reference in another coordinate system than the
mosaics (e.g. a lidar model in another EPSG) is reprojected: its grey
version, in `out_dir/_references/`, is made in the coordinate system of
the mosaics.

**Elevation models** (`dem = TRUE`): the elevation models made with the
mosaics (`keep_dem = TRUE` of
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md),
folder `dem/` next to `mosaics_dir`, same file names) are moved with
**the same transformation as their orthomosaic**, so that the two
products of a date keep exactly the same geometry; they are written in
`out_dir/dem/`. Their own geometry is not measured.

## Usage

``` r
align_mosaics(
  mosaics_dir,
  out_dir,
  mode = c("fixed", "previous", "nearest"),
  method = c("local", "global"),
  reference = NULL,
  same_geometry = FALSE,
  dem = FALSE,
  n_cores = "auto",
  ...
)
```

## Arguments

- mosaics_dir:

  character. Folder of the orthomosaics (e.g. `out_dir/orthomosaics` of
  [`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md)),
  or **one mosaic** (a `.tif` file; a date in its name is then not
  needed). One mosaic needs a `reference`.

- out_dir:

  character. Folder of the aligned mosaics. With one mosaic, also the
  path of the aligned file (a `.tif` name: written under this name; a
  folder: same name as the mosaic). The journal, tie points and grey
  references are written in its folder. The aligned file never replaces
  the mosaic.

- mode:

  character. Reference of each mosaic: `"fixed"` (default, one
  reference), `"previous"` or `"nearest"` (see Description).

- method:

  character. `"local"` (grid of tie points, mosaics warped) or
  `"global"` (one shift per mosaic, not resampled). See Description.

- reference:

  character. `"fixed"`: the reference raster (needed); `"nearest"`:
  folder of dated reference rasters; `"previous"`: the raster on which
  the first mosaic is aligned (without it, the series stays on the
  geometry of its first date).

- same_geometry:

  `FALSE` (default) or `TRUE`: all the mosaics of `mosaics_dir` have the
  **same geometry** (e.g. one Time-SIFT chunk made by an older version
  of canobsR, without `plan.csv`, or maps derived from such mosaics):
  one transformation for all (see Details). For several chunks, give
  `plan` instead.

- dem:

  `FALSE` (default), `TRUE` (folder `dem` next to `mosaics_dir`, as
  written by
  [`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md))
  or the folder of the elevation models: the elevation model of each
  mosaic (same file name) is moved with the transformation of its
  orthomosaic, in `out_dir/dem/`. Can be added afterwards: run again
  with `dem = TRUE`, the mosaics already aligned are not aligned again.

- n_cores:

  Parallel processes of AROSICS: an integer, or `"auto"` (default): the
  processors minus a few left free, limited by the memory (each process
  holds a copy of the matching band of the mosaic: about 2.5 GB for 300
  ha at 5 cm), at most 60 on Windows. The choice is printed for each
  mosaic.

- ...:

  Advanced options (an unknown name is an error): `ref_resolution`
  (`"auto"`: the pixel size of the coarsest raster, reference or mosaic,
  at least 0.5 m; or a size in metres), `min_ref_coverage` (0.9),
  AROSICS parameters, **in pixels** (defaults: fixed distances converted
  to pixels, see section *Parameters of AROSICS in pixels*): `grid_res`
  (local only: distance between tie points, in pixels of the mosaic;
  default 10 m), `window_size` (matching window, in pixels at
  `ref_resolution`; default 100 m per tie point for `"local"`, 256 m for
  the single window of `"global"`), `window_pos` (global only: `c(x, y)`
  centre of the matching window, in map units of the reference; default
  the centre of the overlap), `max_shift` (largest shift, in pixels at
  `ref_resolution`; default 30 m), `max_iter` (100), `vector_map` (local
  only; TRUE: a JPEG map of the shifts measured, one arrow per valid tie
  point over the mosaic, `out_dir/tie_points/<mosaic>_vector_map.jpeg`;
  the zones without arrow have no valid tie point), `min_reliability`
  (reliability estimated by AROSICS, in %; local: 60, each tie point
  below it is rejected; lower it, e.g. to 30, when most tie points are
  rejected for reliability (AROSICS then says so in the log), at the
  risk of keeping more false matches; global: 50, the mosaic fails below
  it), `max_memory_gb` (memory AROSICS may use, for `n_cores = "auto"`;
  default 75 % of the RAM), `min_points` (local only; 10: fewer valid
  tie points = failure), `resampling` ("cubic"); `overwrite` (FALSE),
  `on_error` ("continue" or "stop"), `epochs` (names of the mosaics to
  align, default all), `share_by_chunk` (TRUE: one measure of the shifts
  per Time-SIFT chunk and reference, see Details), `plan` (which mosaics
  share their geometry: the `plan.csv` of
  [`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md),
  found by default next to `mosaics_dir`, another CSV, or a data.frame,
  with a column `chunk` and a column `date` (YYYYMMDD), `epoch` or
  `file`; see Details), `max_candidates` (mosaics of a chunk tried in
  turn: 3 for `"local"`, all for `"global"`).

## Value

Invisibly, the journal (also in `out_dir/align_journal.csv`): a
data.frame with one row per mosaic (`epoch`, `date`, `file`,
`reference`, `method`, `status`: "anchor", "done" or "failed"; quality
of the measure: `n_candidates` (local: tie points of the grid where a
match was tried), `n_points` (local: valid tie points), `rejected_pct`
(local: % of the candidates rejected), `reliability` (% estimated by
AROSICS: median of the valid tie points for local, of the single window
for global), `shift_x_m`, `shift_y_m` (median shift for local),
`shift_max_m`, `coverage_ha`, `seconds`, `message`, `dem` (status of the
elevation model), `versions` (canobsR, AROSICS, GDAL)). A warning lists
the mosaics that failed (and those to CHECK). The same information is
written in the metadata of each aligned GeoTIFF (`terra::describe(file)`
in R, `gdalinfo`, or QGIS: Properties \> Information).

## Details

**One transformation per chunk.** The mosaics of a Time-SIFT chunk of
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md)
have the same geometry: the same shifts align them all on a given
reference. When its `plan.csv` is found (in the parent folder of
`mosaics_dir`), the shifts are measured once per chunk and reference,
then applied to the other mosaics of the chunk: as many measures as
chunks instead of dates, and a mosaic that cannot be measured (clouds,
another season, little texture) is still aligned, with the shifts of its
chunk. Column `transform_from` of the journal: the mosaic on which the
shifts were measured.

Without `plan.csv` (mosaics made by an older version, or maps derived
from the mosaics, such as predictions), say which mosaics share their
geometry: `same_geometry = TRUE` (all the mosaics of the folder: one
chunk), or `plan`, a data.frame (or CSV) such as
`data.frame(date = c("20260112", "20260127"), chunk = c("A", "B"))`; the
mosaics not in the plan are measured one by one.

How the shifts of a chunk are measured: `"local"`: on the mosaic
covering the largest area (or the next ones, up to `max_candidates`, if
it fails); `"global"` (seconds per measure): on up to 5 mosaics (largest
first, until 5 measures succeed), and the **median** shift is applied to
the whole chunk. A mosaic whose own measure differs from this median by
more than 2 pixels (at least 1 m) is flagged `CHECK` (column `message`,
summary and warning): it may not have the same geometry (another chunk,
another drone).

## Parameters of AROSICS in pixels

The parameters of AROSICS are given in pixels, as in AROSICS itself, but
not all of the same image: `grid_res` in pixels of the mosaic,
`window_size` and `max_shift` in pixels at `ref_resolution` (the grey
reference used for the matching). **Their defaults are distances**,
converted to pixels at the resolution found, so that they cover the same
ground whatever the pixel size of the rasters; the log prints the values
used (e.g. `window_size 366 px = 256 m`):

|  |  |  |  |
|----|----|----|----|
| Parameter | Default | Mosaics at 5 cm (matching at 0.5 m) | Rasters at 0.7 m (matching at 0.7 m) |
| `grid_res` (local) | 10 m | 200 px of the mosaic | 14 px of the mosaic |
| `window_size` (local) | 100 m | 200 px | 143 px |
| `window_size` (global) | 256 m | 512 px | 366 px |
| `max_shift` | 30 m | 60 px | 43 px |

A value given is in pixels: pixels = metres / pixel size, e.g. a tie
point every 25 m on mosaics at 5 cm: `grid_res = 25 / 0.05 = 500`; one
window of 500 m at 0.7 m: `window_size = 500 / 0.7 = 714`. With a
`ref_resolution` given, `window_size` and `max_shift` are pixels of that
size.

## Examples

``` r
if (FALSE) { # \dontrun{
# all the dates on a lidar surface model (mode "fixed", the default)
align_mosaics("D:/bouamir/2_mosaics/orthomosaics", "D:/bouamir/3_aligned",
              reference = "D:/bouamir/lidar/dsm_2022.tif")
# same, one global shift per mosaic (no warping)
align_mosaics("D:/bouamir/2_mosaics/orthomosaics", "D:/bouamir/3_aligned_global",
              reference = "D:/bouamir/lidar/dsm_2022.tif", method = "global")
# the first date on the lidar, then each date on the one before
align_mosaics("D:/bouamir/2_mosaics/orthomosaics", "D:/bouamir/3_aligned_previous",
              mode = "previous", reference = "D:/bouamir/lidar/dsm_2022.tif")
# each date on the closest of a set of dated references
align_mosaics("D:/bouamir/2_mosaics/orthomosaics", "D:/bouamir/3_aligned_refs",
              mode = "nearest", reference = "D:/bouamir/references")
# one mosaic, written under another name in another folder
align_mosaics("E:/mosa/20261015_CocoaForFlux_ORTHO.tif", "E:/mosa/aligned/20261015_CocoaForFlux_ORTHO_aligned.tif",
              reference = "D:/lidar/dsm.tif")
# maps of predictions at 0.7 m, made from the mosaics of one Time-SIFT chunk (no plan.csv): one global shift for all
align_mosaics("D:/preds/2026", "D:/preds/2026_aligned", method = "global",
              reference = "D:/preds/20251227_pred.tif", same_geometry = TRUE)
# same, two chunks
align_mosaics("D:/preds/2026", "D:/preds/2026_aligned", method = "global",
              reference = "D:/preds/20251227_pred.tif",
              plan = data.frame(date = c("20260112", "20260127", "20260212"), chunk = c("A", "B", "B")))
# with the elevation models of generate_mosaics(keep_dem = TRUE), moved like their orthomosaic
align_mosaics("D:/bouamir/2_mosaics/orthomosaics", "D:/bouamir/3_aligned",
              reference = "D:/bouamir/lidar/dsm_2022.tif", dem = TRUE)
} # }
```
