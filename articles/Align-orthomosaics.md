# Co-registration of a series of orthomosaics

The mosaics of one Time-SIFT chunk are consistent with each other, but
two chunks, or two drones, can be shifted by some decimetres to metres:
the mosaics are placed by the GPS of the drone, which is not more
accurate. Following a tree crown over time needs mosaics that overlay to
a few centimetres:
[`align_mosaics()`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)
co-registers all the mosaics of a series with
[AROSICS](https://github.com/GFZ/arosics) (Scheffler et al. 2017).

**A reference is needed**: a well georeferenced raster of the site, on
which the mosaics are aligned, e.g. a lidar model (surface model, canopy
height model, intensity image) or an orthophoto with ground control
points. By default (`mode = "fixed"`) all the dates are aligned on it:

``` r

library(canobsR)
align_mosaics("D:/bouamir/2_mosaics/orthomosaics", "D:/bouamir/3_aligned",
              reference = "D:/bouamir/lidar/dsm_2022.tif")
```

## How it works

Two choices: **on what** each mosaic is aligned (`mode`: one reference,
the previous date, or the closest of several dated references) and
**how** it is corrected (`method`: local or global).

For each mosaic (the *target*):

1.  its **reference** (`mode`) is aggregated to the **matching
    resolution** (`ref_resolution = "auto"`): 0.5 m when the reference
    and the mosaics are finer (at 5 cm the result is practically the
    same, many times faster), otherwise the pixel size of the coarsest
    of them (e.g. 0.7 m: never finer than the rasters). An RGB raster (a
    reference orthophoto, or a mosaic of the series in mode
    `"previous"`) is converted to grey, the mean of its RGB bands (white
    background = no data). A single-band reference, such as a lidar
    model, keeps its values (band 1, only aggregated): the channels of
    an RGB image are averaged, never the values of a lidar model.
    AROSICS then matches the grey level of the mosaic with this band;
2.  AROSICS measures the shift between the target and the reference
    (`method`):
    - `"local"` (default): on a **grid of tie points** (one every 10 m:
      200 pixels of a target at 5 cm), by correlation of windows of 100
      m of the reference (200 x 200 pixels at 0.5 m), and removes the
      unreliable points;
    - `"global"`: **one shift** for the whole mosaic, by correlation of
      a single window of 256 m of the reference (512 x 512 pixels at 0.5
      m), at the centre of the overlap or at `window_pos`;
3.  the correction is applied to the whole target, at its own
    resolution, and the aligned mosaic is written in `out_dir` with the
    same file name:
    - `"local"`: the shifts, interpolated between the points, **warp**
      the target (resampled);
    - `"global"`: the target is **moved** as a whole (its origin
      changes; the pixels are not resampled).

## Three modes: on what each date is aligned

### `"fixed"` (default): all the dates on one reference

``` r

library(canobsR)
mosaics <- "D:/bouamir/2_mosaics/orthomosaics"
lidar   <- "D:/bouamir/lidar/dsm_2022.tif"

align_mosaics(mosaics, "D:/bouamir/3_aligned", reference = lidar)
```

Each mosaic is aligned directly on the same reference, so errors cannot
accumulate along the series. The reference can be an RGB orthophoto or a
single-band raster such as a lidar model. Works best when the reference
and the mosaics look alike (season, resolution, what the band shows; see
*When the alignment is poor in a part of the site*).

### `"previous"`: the first date on the reference, then each date on the one before

``` r

library(canobsR)
mosaics <- "D:/bouamir/2_mosaics/orthomosaics"
lidar   <- "D:/bouamir/lidar/dsm_2022.tif"

align_mosaics(mosaics, "D:/bouamir/3_aligned_previous", mode = "previous", reference = lidar)
```

The mosaics are taken in chronological order (date in the file name;
with one transformation per chunk, the chunks in the order of their
measured mosaics). The **first date is aligned on the reference**. Then
each mosaic is aligned on the **last mosaic already aligned** that
covers at least 90 % of the site (of the largest mosaic): a partial
flight is aligned, but is not used as a reference. Each date is thus
compared with a recent one (similar vegetation, similar light), which
matches better than a reference of another season or another sensor;
small errors can accumulate along a long series.

Without `reference`, the first date is the **anchor** of the series: it
is not moved (with the mosaics of its chunk), and the series is
consistent with itself but placed by the GPS of the drone on that date.

### `"nearest"`: each date on the closest of several dated references

``` r

library(canobsR)
mosaics <- "D:/bouamir/2_mosaics/orthomosaics"
refs    <- "D:/bouamir/references"     # ref_20220115.tif, ref_20230120.tif, ... (date in the file names)

align_mosaics(mosaics, "D:/bouamir/3_aligned_refs", mode = "nearest", reference = refs)
```

`reference` is a folder of rasters with a date in their file name. Each
mosaic is aligned on the closest one in time, before or after (the one
before if two are as close): useful for long series with one reference
per year or per season (e.g. a few mosaics carefully aligned on a lidar
model, one per season).

In all the modes, the reference can be in **another coordinate system**
than the mosaics (e.g. a lidar model in another EPSG): its grey version,
in `out_dir/_references/`, is then made in the system of the mosaics;
the reference itself is not modified. A reference without coordinate
system is refused (define it first, e.g. with `gdal_edit.py -a_srs`).

## Local or global?

|  | `method = "local"` (default) | `method = "global"` |
|----|----|----|
| Corrects | a shift that varies across the site: tilt, bowl shape, parts of a chunk placed by GPS | one shift for the whole mosaic |
| Mosaic | warped and resampled | moved only, pixels unchanged |
| Needs | texture over the whole site (`min_points` reliable tie points) | texture in one window |
| Speed | minutes per measure (many windows) | seconds |
| Journal | `n_points`, median shift | `reliability` (%), shift |

Between Time-SIFT chunks, or between drones, the difference is rarely a
pure translation: the SfM of each chunk has its own small deformations,
so `"local"` is the default. `"global"` is enough when the mosaics are
only offset (GPS of the drone), when the site has too little texture for
a grid of tie points, or to avoid any resampling. Both can be compared
on the same series in two `out_dir`:

``` r

align_mosaics(mosaics, "D:/bouamir/3_aligned", reference = lidar)                          # local
align_mosaics(mosaics, "D:/bouamir/3_aligned_global", reference = lidar, method = "global")
```

Run again in the same `out_dir` with the other method, the mosaics are
aligned again.

## One transformation per chunk

The mosaics of one Time-SIFT chunk of
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md)
have the same geometry: the same shifts align them all on a given
reference. When the mosaics come from
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md)
(its `plan.csv` is found next to the `orthomosaics` folder),
[`align_mosaics()`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)
therefore measures the shifts **once per chunk and per reference**, on
the mosaic of the chunk that covers the largest area (if it fails, on
the next one, up to 3), and applies them to the other mosaics of the
chunk. Measuring the shifts is the longest step: a series of 100 dates
in 11 chunks needs 11 measures instead of 100.

It also aligns the mosaics that **cannot be measured** themselves
(clouds, another season, little texture): they get the shifts of their
chunk.

This is only valid for mosaics of the **same chunk** aligned on the
**same reference**: in mode `"nearest"`, the mosaics of a chunk with
different nearest references get one measure per reference; mosaics not
in the plan are measured one by one. The column `transform_from` of the
journal gives, for each mosaic, the mosaic on which its shifts were
measured. `share_by_chunk = FALSE` measures every mosaic (for example to
check that a chunk is consistent); `plan = "..."` gives the plan when it
is elsewhere.

**Without `plan.csv`** (mosaics made by an older version of canobsR, or
maps derived from the mosaics), say which mosaics share their geometry:

``` r

# all the mosaics of the folder come from one chunk
align_mosaics(mosaics, "D:/bouamir/3_aligned", reference = lidar, same_geometry = TRUE)
# several chunks: a table with a column chunk, and a column date (YYYYMMDD), epoch or file
plan <- data.frame(date  = c("20220427", "20220511", "20220525", "20220608"),
                   chunk = c("A",        "A",        "B",        "B"))
align_mosaics(mosaics, "D:/bouamir/3_aligned", reference = lidar, plan = plan)
```

**How the shifts of a chunk are measured.** `method = "local"`: on the
mosaic covering the largest area (if it fails, on the next one, up to
`max_candidates`, 3). `method = "global"`, seconds per measure: on up to
5 mosaics of the chunk (largest first, until 5 measures succeed), and
the **median** of their shifts is applied to the whole chunk. A mosaic
whose own measure differs from this median by more than 2 pixels (at
least 1 m) is marked `CHECK` (summary, column `message` of the journal,
warning): it received the shift of the chunk, but may not have the same
geometry (another chunk or another drone in the folder): align it apart
if so (`epochs`, or its own chunk in `plan`).

## Maps derived from the mosaics, coarser rasters

[`align_mosaics()`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)
aligns any dated single-band or RGB rasters, not only orthomosaics: for
example maps of predictions (probability of a class, at 0.7 m) made from
mosaics that were not aligned, on a map of predictions that is well
placed. Two things differ from 5 cm mosaics:

- **the resolution**: the matching is done at the pixel size of the
  coarsest raster (here 0.7 m), and the defaults of the AROSICS
  parameters are distances converted to pixels at this resolution
  (window of 256 m = 366 pixels at 0.7 m for `"global"`; the log prints
  them);
- **the content changes from date to date**: a map of a phenological
  state does not look the same in another season, so many dates cannot
  be measured. All the maps made from one Time-SIFT chunk have its
  geometry: give it (`same_geometry = TRUE` or `plan`), and each date
  gets the shift of its chunk, measured on the dates that match.

``` r

align_mosaics("D:/preds/2026", "D:/preds/2026_aligned", method = "global",
              reference = "D:/preds/20251227_pred.tif", same_geometry = TRUE)
```

If the orthomosaics themselves are available, aligning them (better
texture) and applying the same shift to the maps is more robust: with
`method = "global"`, the shift of each date is in the journal
(`shift_x_m`, `shift_y_m`), and `terra::shift(terra::rast(map), dx, dy)`
moves a map the same way.

## When the alignment is poor in a part of the site

With `method = "local"`, a zone without valid tie points gets the shifts
of the nearest valid points, interpolated or extrapolated: it can end up
worse than before the alignment. To find out, look at the **map of the
shifts** written for each mosaic measured,
`out_dir/tie_points/<mosaic>_vector_map.jpeg`: one arrow per valid tie
point over the mosaic (length: the shift multiplied by 15; colour: the
shift in metres); a zone without arrows has no valid tie point. For more
detail, open the tie points of the mosaic (`out_dir/tie_points/*.csv`,
coordinates `X_MAP`, `Y_MAP`) in QGIS over the mosaic: the valid points
have `OUTLIER = False` and `ABS_SHIFT` other than -9999; look at their
density and at `RELIABILITY` in the zone. Then:

- **a reference that looks more like the photos**: AROSICS correlates
  grey levels. A lidar surface model gives heights, not brightness: few
  points pass the reliability filter when they look too different (the
  log of AROSICS then says that most tie points have a reliability lower
  than 60 %). A hillshade of the surface model (sun from the side of the
  flights;
  [`terra::shade()`](https://rspatial.github.io/terra/reference/shade.html)
  in R), or a lidar intensity image, often looks closer to an RGB photo;
- **larger matching windows**, more robust in low texture:
  `window_size = 400` (200 m at 0.5 m);
- **a lower reliability threshold** for the tie points:
  `min_reliability = 30` (60 by default) keeps more points, but also
  more false matches: check the result in QGIS; a smaller `max_shift`
  (e.g. `20`, 10 m at 0.5 m, when the real shifts are a few metres)
  removes the false matches far away;
- **`method = "global"`**, if the mosaic is only offset: one shift, no
  deformation, nothing extrapolated;
- a reference of the **same season** and resolution, or
  `mode = "previous"` after a first date well aligned.

### What to read in the log

For each mosaic measured with `method = "local"`, AROSICS prints how its
tie points were kept or removed. The lines to look at, and the journal
columns that summarise them (`align_journal.csv`):

| Log of AROSICS | Meaning | Journal |
|----|----|----|
| `Calculating tie point grid (N points)` | candidates: points of the grid (`grid_res`) | `n_candidates` |
| `Found N matches` | candidates where a correlation was found |  |
| `N tie points flagged by level 1 filtering (reliability)` | removed: reliability under `min_reliability` (60 %) |  |
| `... level 2 filtering (SSIM)` | removed: the match does not make the images more alike |  |
| `... level 3 filtering (RANSAC)` | removed: shift inconsistent with its neighbours |  |
| `N valid tie points remain after filtering` | **the points used to warp the mosaic** | `n_points`, `rejected_pct` |
| `More than 70% of the found tie points have a reliability lower than 60%` | the reference and the mosaic look too different for these windows |  |

Many candidates but few valid points, most of them removed by level 1
(reliability): the windows are too small for this reference, or the
reference does not look like the photos.

### Example: one mosaic on a lidar surface model

A mosaic of 137 ha at 5 cm aligned on a lidar surface model (one band of
heights), with the default settings:

``` r

align_mosaics("E:/mosa/20261015_CocoaForFlux_ORTHO.tif",
              "E:/mosa/aligned/20261015_CocoaForFlux_ORTHO_aligned.tif",
              reference = "D:/lidar/dsm.tif")
```

    Calculating tie point grid (13784 points) using 42 CPU cores...
    Found 7981 matches.
    7851 tie points flagged by level 1 filtering (reliability).
    392 tie points flagged by level 2 filtering (SSIM).
    0 tie points flagged by level 3 filtering (RANSAC)
    130 valid tie points remain after filtering.

Only 130 valid points of 13784 candidates: almost all were removed for
their reliability. Three quarters of the site were well placed, but the
north-east quarter had no valid point: its shifts were extrapolated, and
it ended up worse than before the alignment. With larger matching
windows:

``` r

align_mosaics("E:/mosa/20261015_CocoaForFlux_ORTHO.tif",
              "E:/mosa/aligned_w400/20261015_CocoaForFlux_ORTHO_aligned.tif",
              reference = "D:/lidar/dsm.tif", window_size = 400)
```

    Found 10413 matches.
    5104 tie points flagged by level 1 filtering (reliability).
    208 tie points flagged by level 2 filtering (SSIM).
    224 tie points flagged by level 3 filtering (RANSAC)
    5083 valid tie points remain after filtering.

5083 valid points over the whole site, and the whole mosaic well placed.
What `window_size = 400` changes: each tie point is measured by
correlating a window of 400 x 400 pixels of the reference at 0.5 m (200
m instead of 100 m). A larger window contains more crowns, so its
pattern is more distinctive and the match more reliable, especially when
the reference shows something else than the photos (heights instead of
brightness). In return, each point is longer to compute (12 min instead
of 7 here), and the shift of each point is an average over a larger area
(the local deformations finer than about 200 m are smoothed). The tie
points stay as dense (`grid_res` unchanged): only the size of the
windows around them changes.

## One mosaic

[`align_mosaics()`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)
also takes **one mosaic** (a `.tif` file, a date in its name is then not
needed) and a reference. `out_dir` is then the path of the aligned file
(or a folder: same name as the mosaic):

``` r

align_mosaics("E:/mosa/20261015_CocoaForFlux_ORTHO.tif",
              "E:/mosa/aligned/20261015_CocoaForFlux_ORTHO_aligned.tif",
              reference = "D:/lidar/dsm.tif")
```

The journal, tie points and grey references are written in the folder of
the aligned file. The aligned file never replaces the mosaic (same path
refused).

## Elevation models: the same transformation as the orthomosaic

With `keep_dem = TRUE`,
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md)
also makes the elevation model (DSM) of each date, in the folder `dem`
next to `orthomosaics`, with the same file names. `dem = TRUE` moves
each elevation model with **the transformation measured on its
orthomosaic**: the two products of a date come from the same
reconstruction, so they keep exactly the same geometry (the elevation
model is not matched on its own).

``` r

align_mosaics("D:/bouamir/2_mosaics/orthomosaics", "D:/bouamir/3_aligned", dem = TRUE)
```

The aligned elevation models are written in `out_dir/dem/` (resampled
bilinearly with the local method; with the global method, only their
origin moves). `dem` can also be the path of another folder of elevation
models. It can be added afterwards: run again with `dem = TRUE`, the
mosaics already aligned are not aligned again. Column `dem` of the
journal: `done`, `no elevation model` or `failed`.

## Results, interruptions, failures

The mosaics of `mosaics_dir` are only read: `out_dir` must be another
folder
([`align_mosaics()`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)
refuses `mosaics_dir` itself or a folder inside it). In `out_dir`: the
aligned mosaics, `align_journal.csv`, `tie_points/` (the tie points of
each measure: position, shift, reliability, and the map of the shifts
`<mosaic>_vector_map.jpeg`), `transforms/` (the shifts measured, applied
to the other mosaics of the chunk), `_references/` (the grey references,
kept to save time when running again), `logs/` (the log of the run, and
`gdal_warnings.log`: the warnings of GDAL, such as
`Value 255 ... changed to 254`, kept out of the console and counted in
one line at the end) and `dem/` (with `dem = TRUE`).

``` r

j <- read.csv("D:/bouamir/3_aligned/align_journal.csv")
j[, c("epoch", "reference", "status", "n_candidates", "n_points", "rejected_pct", "reliability", "shift_x_m", "shift_y_m")]
plot(as.Date(as.character(j$date), "%Y%m%d"), sqrt(j$shift_x_m^2 + j$shift_y_m^2),
     xlab = "date", ylab = "median shift corrected (m)")
```

Quality of each measure: `n_candidates` (local: tie points of the grid
where a match was tried), `n_points` (valid tie points), `rejected_pct`
(% of the candidates rejected by the filters of AROSICS), `reliability`
(% estimated by AROSICS: median of the valid tie points for local, of
the single window for global), the shifts. The mosaics that received the
transformation of another mosaic of their chunk (`transform_from`) have
no values of their own (with `method = "global"`, `shift_x_m` and
`shift_y_m` give the shift applied to them). The number of valid points
is not a measure of the accuracy: look at the aligned mosaics in QGIS
(swipe between two dates).

`status` is `anchor`, `done` or `failed` (with the error in `message`):
a mosaic fails when fewer than 10 tie points are reliable (clouds, haze,
flight over another area, very different season): it is then not used as
a reference.
[`align_mosaics()`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)
ends with a **summary** (also in `out_dir/logs/align.log`): one line per
mosaic with its result (`aligned`, `NOT aligned` or `CHECK`), its shift,
the quality of the measure and a note (the cause of a failure, or the
mosaic whose shift it received); then, if some mosaics are not aligned,
what to try. When several mosaics measured have the same shift, the
summary says so: they probably come from one chunk, and
`same_geometry = TRUE` (or `plan`) gives that shift to the mosaics that
could not be measured. A **warning** then lists the mosaics not aligned:
they are not in `out_dir`, so the next steps do not have them.

**Provenance**: column `versions` of the journal (canobsR and its
commit, AROSICS, GDAL), and, in the metadata of each aligned GeoTIFF,
the source file, the reference, the parameters, the quality of the
measure and the versions (keys `CANOBS_ALIGN_*`; those of
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md),
`CANOBS_MOSAIC_*`, are kept):
`terra::describe("D:/bouamir/3_aligned/20220427.tif")`, or QGIS:
Properties \> Information. Like
[`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md),
**running the same command again resumes** after an interruption and
retries the failed mosaics only.

## Options

Advanced options of
[`align_mosaics()`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)
(see
[`?align_mosaics`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md)),
with the values used on the canobs sites:

| Option | Default |  |
|----|----|----|
| `ref_resolution` | `"auto"` | matching resolution (m): the pixel of the coarsest raster, at least 0.5 m |
| `min_ref_coverage` | 0.9 | `"previous"`: minimum coverage of a reference, relative to the largest mosaic |
| `grid_res` | 10 m | local: distance between tie points, pixels of the mosaic (200 at 5 cm) |
| `window_size` | 100 m (local), 256 m (global) | size of the matching windows, pixels at `ref_resolution` (200 and 512 at 0.5 m) |
| `window_pos` | centre of the overlap | global: `c(x, y)` centre of the matching window, map units of the reference |
| `min_reliability` | 60 (local), 50 (global) | reliability estimated by AROSICS (%): local, below it a tie point is rejected; global, below it the mosaic fails |
| `max_shift` | 30 m | largest shift searched, pixels at `ref_resolution` (60 at 0.5 m) |
| `max_iter` | 100 | iterations of the matching |
| `n_cores` | `"auto"` | parallel processes: processors minus a few, limited by the memory (each process holds a copy of the mosaic band used for matching, ~2.5 GB for 300 ha at 5 cm); an argument of the function |
| `max_memory_gb` | 75 % of the RAM | memory that AROSICS may use, for `n_cores = "auto"` |
| `min_points` | 10 | local: fewer reliable tie points, failure |
| `epochs` | all | names of the mosaics to align, e.g. `c("20220427", "20220511")` |
| `share_by_chunk` | TRUE | one measure per chunk and reference (needs `plan.csv`, `plan` or `same_geometry`) |
| `plan` | found | `plan.csv` of [`generate_mosaics()`](https://umr-amap.github.io/canobsR/reference/generate_mosaics.md), another CSV or a data.frame (`chunk` and `date`, `epoch` or `file`) |
| `same_geometry` | FALSE | all the mosaics: one chunk (an argument of the function) |
| `max_candidates` | 3 (local), all (global) | mosaics of a chunk tried in turn if the measure fails |

The parameters of AROSICS are in pixels, as in AROSICS itself, but not
all of the same image: `grid_res` in pixels of the mosaic, `window_size`
and `max_shift` in pixels at the matching resolution (`ref_resolution`).
Their **defaults are distances** (table above), converted to pixels at
the resolution found, so that they cover the same ground for mosaics at
5 cm or maps at 0.7 m; the log prints the values used
(e.g. `window_size 366 px = 256 m`). A value given is in pixels: pixels
= metres / pixel size, e.g. a tie point every 25 m on mosaics at 5 cm:
`grid_res = 25 / 0.05 = 500`; one window of 500 m at 0.7 m:
`window_size = 500 / 0.7 = 714`
([`?align_mosaics`](https://umr-amap.github.io/canobsR/reference/align_mosaics.md),
section Parameters of AROSICS in pixels).
