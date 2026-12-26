# SMITE files

SMITE is the lab's MATLAB package for single-molecule localization microscopy. Its results files
(`*_Results.mat`, MATLAB v7.3) hold the localizations in a structure called `SMD`. SMLMio reads
an SMD into a [`SmiteSMLD`](@ref) and writes SMLDs of fit emitters back as an SMD. This page
holds the rules for both directions; the docstrings of [`load_smite_2d`](@ref),
[`load_smite_3d`](@ref) and [`save_smite`](@ref) link here.

## Units

SMITE and SMLMCore place positions differently:

| | SMITE's SMD | SMLMCore |
|---|---|---|
| `X`, `Y` | pixels; (1, 1) is the camera's corner, (1.5, 1.5) the center of the top-left pixel | µm from the camera's corner |
| `X_SE`, `Y_SE` | pixels | µm |
| `Z`, `Z_SE` | µm | µm |
| `Photons` | photons | photons |
| `Bg` | photons per pixel | photons per pixel |

Loading converts `x = (X - 1) * PixelSize` and `σ_x = X_SE * PixelSize` (the same for `y`);
saving converts back. The camera is an `IdealCamera` of `XSize` by `YSize` pixels of
`PixelSize` µm.

The origin is the one of SMITE's fit: it integrates the spot over pixel `ii` from `ii` to `ii + 1`,
so a position in a fit box counts from the box's edge, and SMITE adds the box's first pixel, counted
from 1. A spot on the center of the image's pixel (row 20, column 30) has `Y = 20.5`, `X = 30.5`.
SMITE's simulator draws by the same rule. SMITE's own guide says that (1, 1) is a pixel's center;
its fits do not follow that. SMLMio 0.1.0 and 0.1.1 did (`x = (X - 0.5) * PixelSize`), so their
positions from a SMITE file are half a pixel larger in `x` and `y` than they should be.

A file that 0.1.0 or 0.1.1 saved from localizations made in Julia holds `X` and `Y` by the old rule. The
loaders recognize such a file, read it by the old rule and warn that they did. A file those versions
saved from localizations loaded from SMITE holds SMITE's own `X` and `Y` and loads by SMITE's rule.
Three kinds of file can still load half a pixel off, because the two were mixed before such a save or
MATLAB saved the file again. Check their positions against the images (half a pixel is
`metadata["pixel_size"] / 2`):

- SMITE's localizations saved without their metadata look like ones made in Julia. They load half a
  pixel too large, with the warning.
- Localizations made in Julia and saved with the metadata of a SMITE file, or of a file 0.1.2 or later
  saved, or joined to those of such a file, look like SMITE's. They load half a pixel too small, without a warning.
- A file of localizations made in Julia that MATLAB then saved again loads half a pixel too small, with
  a warning. An SMD built by hand in MATLAB with the same fields gets that warning too.

`save_smite` now writes its version as a field `SMLMio` of the `SMD`, and such an `SMD` is never taken
for an old one. The field stays with its `SMD`, so an old and a new one in the same file are told apart;
when MATLAB saved that file, the last case above holds for the old one.

`X` is the column and `Y` the row of the array SMITE fitted, which is not always the array SMLMio's
readers return: see [Positions on a recording's images](@ref). SMITE's frame connection sums
`Photons` and `Bg` over the frames it joins. Other SMD fields stay in SMITE's units in the
metadata (`PSFSigma` and `DriftX` are in pixels). SMLMCore's
[conventions](https://JuliaSMLM.github.io/SMLMCore.jl/stable/guide/conventions/) describe its
side.

## Positions on a recording's images

SMITE fits the frames of a MIC file as the file stores them, `Y` along the first dimension and `X`
along the second. [`load_mic_h5`](@ref) returns every image as `[y, x]`, so it turns frames stored
`[x, y]`, as MATLAB wrote them ([Image layout](@ref)). For such a recording, `x` and `y` of the
localizations `load_smite_2d` returns are therefore exchanged relative to the images
`load_mic_h5` returns, and so are `XSize` and `YSize`. The results file does not say how its
recording was stored, so nothing warns, and square images hide it.

Two more settings move a position. SMITE's drift correction, on by default, subtracts `DriftX` and
`DriftY` (pixels, one row per frame, one column per dataset; empty when it was off). And when
`SMF.Data.DataROI` is set, SMITE fits only that region, and positions count from the region's first
row and column; its elements 5 and 6 are the first frame fitted and the step between frames. The
`SMF` is in SMITE's results file, but SMLMio does not read it. The pixel under a localization `e` is
then:

```julia
images, dataset_indices = load_mic_h5("path/to/mic_data.h5")
px, DriftX, DriftY = (smld.metadata[key] for key in ("pixel_size", "DriftX", "DriftY"))
row1, column1 = 1, 1            # SMF.Data.DataROI(1:2), when SMITE fitted a region
frame1, step = 1, 1             # SMF.Data.DataROI(5:6), when it fitted some of the frames

X = e.x / px + (isempty(DriftX) ? 0 : DriftX[e.frame, e.dataset])
Y = e.y / px + (isempty(DriftY) ? 0 : DriftY[e.frame, e.dataset])
i, j = ceil(Int, Y) + row1 - 1, ceil(Int, X) + column1 - 1     # as the file stores the frame
k = findfirst(==(e.dataset), dataset_indices) + frame1 - 1 + (e.frame - 1) * step    # when SMITE fitted every block

images[i, j, k]                 # frames stored [y, x]: the SeqSR PC's Julia package
images[j, i, k]                 # frames stored [x, y]: the MATLAB software
```

## Loading

```julia
using SMLMio

smd = SmiteSMD("path/to/results", "localizations_Results.mat")
smld = load_smite_2d(smd)      # Emitter2DFit{Float64}
smld3 = load_smite_3d(smd)     # Emitter3DFit{Float64}, needs Z and Z_SE

smld.metadata["pixel_size"]    # µm per pixel, from the file's PixelSize
smld.metadata["data_size"]     # [YSize, XSize]
smld.metadata["DriftX"]        # every other SMD field, as SMITE wrote it (drift in pixels)
smld.metadata["PValue"]        # if listed (below): one value per file row; emitter e is row e.id
```

Each emitter's `id` is its row in the file. The fields SMITE stacks per localization (its
catSMD list: `PValue`, `LogLikelihood`, `PSFSigma`, `ThreshFlag`, `XBoxCorner`, ...) that the
file holds with one value per row are listed in `metadata["smite_per_localization_fields"]`;
index them by `id`, for example `smld.metadata["PValue"][e.id]`.
`metadata["smite_row_frames"]` and `metadata["smite_row_photons"]` record each row's frame and
photons. To edit or replace a listed field, keep one value per file row, in file-row order:
`save_smite` writes it by row. Some older SMITE files hold such a field with one value per
dataset; in a file with as many localizations as datasets that cannot be told apart.

`n_frames` is SMITE's `NFrames`, the number of frames per dataset, and in SMITE's convention
`frame` runs from 1 to `n_frames` in each dataset; the loaders do not check frames against it.
`n_datasets` is `NDatasets`. An `n_frames` of 0 means "unknown" in the lab's packages.

What the loaders do with fields SMITE leaves empty or writes in another shape:

- **No pixel size.** When the file has no `PixelSize`, or an empty one, pass it:
  `load_smite_2d(smd; pixel_size=0.0978)`. Without it the loader throws; it never assumes one.
  When the file has a pixel size, a `pixel_size` that differs from it by more than one part in
  a million is an error (so a single `PixelSize` matches the decimal it was written from), and
  the file's value is used.
- **Pixel size type.** A MATLAB single `PixelSize` gives an `IdealCamera{Float32}`, as in
  SMLMData 0.7.1; any other pixel size becomes a `Float64` and gives an `IdealCamera{Float64}`.
  A `pixel_size` passed to the loader sets the type only when the file has no `PixelSize`
  (a `Float32` one gives a `Float32` camera). The emitters are `Float64` either way. A pixel
  size that is complex (with a non-zero imaginary part), not finite or not positive is an
  error, and so is a `Float32` one whose camera edges overflow or round onto each other.
- **Sizes and counts.** `XSize` and `YSize` must each be one whole number of at least 1, and
  `NFrames` and `NDatasets` one whole number of at least 0, in `Int`'s range and compared as
  stored, so a count above 2^53 is not rounded. A complex value with a non-zero imaginary part,
  text, several values or a value below the bound is an error naming the field (a complex value
  whose imaginary part is zero is its real part).
- **Optional fields.** The loader decides by the number of values. `Photons_SE`, `Bg_SE`,
  `DatasetNum` and `ConnectID` with one value per localization are used as given, even when that
  number also equals the number of datasets (two localizations in a file of two datasets, say,
  cannot be told from one value per dataset). When the file leaves one empty (SMITE leaves
  `ConnectID` empty before frame connection) or holds it with any other number of values (one per
  dataset in some older SMITE versions, in a file with other numbers of localizations and
  datasets), `Photons_SE` and `Bg_SE` load as `NaN`, `DatasetNum` as 1 and `ConnectID` as 0. The
  raw values of such a field stay in the metadata, `metadata["smite_defaulted_fields"]` lists
  it, and a non-empty field of the wrong length warns.
- **Required fields.** `X`, `Y`, `Photons`, `Bg`, `X_SE`, `Y_SE` and `FrameNum` (and `Z`, `Z_SE`
  in 3D) must hold one value per localization; otherwise the loader throws and names the field.
  `FrameNum`, `DatasetNum` and `ConnectID` must hold whole numbers in `Int`'s range, or the
  loader throws and names the field.
- **No localizations.** SMITE leaves `XSize` and `YSize` empty in a result without
  localizations, so no camera can be built and the loader throws, naming the missing image size.
- **One value each.** SMITE's `catSMD` stores a list for a field that differs between the
  datasets it joins, such as `NFrames` when they differ in length. The loaders throw for a
  `PixelSize`, `XSize`, `YSize`, `NFrames` or `NDatasets` of several values, saying how many the
  file holds; a `pixel_size` passed to the loader does not stand in for such a `PixelSize`.
- **3D.** SMITE's SMD has no `ZSize`. Every `ZSize` stays in the metadata, so `save_smite` writes
  it back, and none is an error: when it is one whole number of at least 0 that fits an `Int`,
  `load_smite_3d` also appends it to `data_size`; any other `ZSize` (several values, text, -1)
  is only kept in the metadata.
  `load_smite_2d` on a file whose `Z` and `Z_SE` hold one number per localization warns that it leaves `Z`
  out (kept in the metadata); SMITE writes `NDims` 2 for its own 3D fits, so `NDims` does not
  say whether a file is 3D.
- **Rows or columns.** An SMD built by hand in MATLAB with row vectors loads like SMITE's
  columns.
- **Cells of numbers.** A per-localization field stored as a MATLAB cell of numbers (single
  and double values together, say) loads like a numeric column, each value checked and
  converted as stored (an integer in a cell is not rounded through single precision). This
  applies to the emitter columns, the fields the loader reads into the emitters (`X`, `Y`,
  `Photons`, `Bg`, `X_SE`, `Y_SE`, `FrameNum`, the optional fields, and `Z`, `Z_SE` in 3D): one
  that holds anything else (text, an empty cell element) is an error naming it, for the
  optional fields too; an empty one is a field left empty. Other per-localization fields
  are not checked or converted: SMITE's `IndSMD`, a cell of vectors of row numbers, stays a
  cell in the metadata.
- **Complex values.** Localizations with a non-zero imaginary part in any position, photon or
  background field are dropped with a warning.
- **Number types.** Positions, photons, background and their uncertainties load as `Float64`,
  whatever the file stores; an integer above 2^53 in one of these fields (in a hand-built file,
  or one 0.1.0 wrote from integer data) can load rounded. Frames, datasets and track ids load as
  `Int`, exactly.

## Saving

```julia
mkpath("output/directory")
save_smite(smld, "output/directory", "processed_Results.mat")
```

`save_smite` takes an SMLD whose emitters have `x`, `y`, `photons`, `bg`, `σ_x`, `σ_y`,
`σ_photons`, `σ_bg`, `frame`, `dataset` and `track_id`, as `Emitter2DFit` and `Emitter3DFit` do
(plus `z` and `σ_z` for 3D), and whose camera has `pixel_edges_x` and `pixel_edges_y`. It can be
a [`SmiteSMLD`](@ref), a `BasicSMLD`, or your own type with `emitters`, `camera`, `n_frames`,
`n_datasets` and `metadata`. `Emitter2D` and `Emitter3D` cannot be saved. The folder must exist.
These are each an `ArgumentError` naming what is wrong, and nothing is written: a missing folder, a folder (or anything but a file) of the file's name, a symlink to nothing, a
name that is no file, an existing file you may not write, a folder in which no new file can be
created (the save writes its new file there first), a camera whose pixels are not uniform and square (its edges,
relative to its first, are not within a thousandth of a pixel of those the loaders rebuild from
`XSize`, `YSize` and the written `PixelSize`), whose edges are not all finite `Float32` or
`Float64` values or integers of at most 2^53 in size, or that
the loaders could not build back (no pixels along an axis, a first pixel of zero or negative
width, a pixel size that is not finite as written, or `Float32` edges that round onto each
other), a value of a type `save_smite` does not save (below), and
metadata keys that are not MATLAB names (an ASCII letter, then up to 62 letters, digits or
underscores; Dict values and arrays of Dicts need such string keys).

Only these checks give an `ArgumentError`. An SMLD that lacks what `save_smite` reads fails
with another error, still before anything is written: an emitter type without the fitted
fields (an `Emitter2D` has no `bg`) with the error for the missing property, and a custom
`AbstractSMLD` whose metadata has a key that is not a string (a `Symbol`) with a `MethodError`
from the metadata copy, before the key check. A failed write is an error from MAT or HDF5.jl; a
failed rename is an `ErrorException` from `save_smite` that names the kept file and quotes the
system's error (below).

The file holds an `SMD` variable in SMITE's layout (MATLAB v7.3), which the loaders read. It
holds no `SMF`, so SMITE tools that also load an `SMF` need one from the original results file. The
`SMD` has one field that is not SMITE's, `SMLMio`, the version of SMLMio that wrote the file. SMITE does
not use it; its `catSMD` warns when only one of the two results it joins has it, or when their versions
differ. The loaders leave it out of the metadata, and a metadata entry of that name is not saved.
The file is written in full to a new file in the same folder (named like `jl_XXXXXX`, created
as any new file there is; the folder needs room for it beside the old file) and then renamed over
the target, so the name holds the old file or the whole new one, never a partial one. A save
that fails while writing (MAT refusing a value, a full disk, a lost network share) leaves an
existing file as it was, removes its new file where it can and creates none at the name (a
program killed during a save can leave its `jl_` file); the data are unchanged in memory, so
save again once the cause is fixed. On a local disk, or on NFS from the same computer, a program
that has the old file open goes on reading the old contents. Two saves to the same file at once
each write a whole file, and the name ends with the one renamed last.

A rename that fails, or is interrupted, keeps the new file, complete, and names it (in the error,
or in a warning for an interruption), so that you can rename it into place. On the lab's network
share (CIFS), as the lab's Linux computers mount it, the share refuses to replace a file another program has open
(two saves to the same file at once can also refuse each other there), and then deletes the old
file, at once or when that program closes it: the name can then hold neither file, and the kept
new file holds the data. Windows also refuses to replace a file another program has open. If a
rename reports an error but the new file is gone from beside the target (NFS can report an error
for a rename it carried out), the error says the save may have completed, and names the file to
check.

HDF5.jl before 0.16.13 does not lock its calls into the HDF5 library, so with those versions
(SMLMio allows HDF5.jl 0.16.10 and later) use MAT and HDF5 from one thread at a time in the whole
session: loads and saves, SMLMio's and any other, the MIC and SMART readers included.

The saved file is a new file, not the old one rewritten: it is owned by whoever saves and has
the mode the folder gives a new file, and a hard link to the old file keeps the old contents.
On the lab's network shares every file shows the same owner and mode, so a replaced file looks
as the old one did. A symbolic link stays a link to the saved file (the file it points to is
replaced). It contains:

- `X`, `Y`, `X_SE`, `Y_SE` in SMITE's pixels, and `Photons`, `Bg`, `Photons_SE`, `Bg_SE`.
  `save_smite` saves the values SMITE files and the lab's packages hold: each of these must be a
  `Float32` or `Float64` (MATLAB single or double). A column of all `Float32` is written as
  single, any other as double, so `Float32` and `Float64` emitters together are written as
  double, never as the cell MAT would write for a mixed vector (which SMITE cannot compute
  with). Any other value (an integer, a `Float16`, a `BigFloat`, a rational, a complex number,
  `missing`, text) is an `ArgumentError` naming the field, the emitter, the value and its type,
  and nothing is written. Positions are computed in `Float64` from the written pixel size, then
  stored as single for `Float32` data; a finite one that would load back infinite, or a
  non-zero uncertainty that would load back as 0 (values far outside any microscope's range), is
  an `ArgumentError` too.
- `Z`, `Z_SE` in µm for `Emitter3DFit` emitters, or for non-empty 3D data whose every emitter
  has properties `z` and `σ_z`, by the same rule. 3D data whose emitters have no `σ_z`, and
  mixed 2D/3D data, save without `Z`, with a warning: an SMD has one `Z` column for all
  localizations, so save 2D and 3D data separately to keep it. The metadata's `Z` and `Z_SE`
  are then not saved either, so they never stand in for the emitters' `z`.
- `XSize`, `YSize`, `PixelSize`, `NFrames`, `NDatasets` and `NDims`. `PixelSize` is single for a
  `Float32` camera, so a generated camera, which starts at 0, loads back the same. It is
  SMLMCore's `get_pixel_sizes` along the axis with more pixels, so a crop of a larger camera gets
  its pixel size although its edges are rounded; the crop loads back with its edges, relative to
  its first, within a thousandth of a pixel. Counts and indices are doubles, as most SMITE
  results files hold them. `n_frames` and `n_datasets`
  must be integers of at least 0, and each emitter's `frame`, `dataset` and `track_id` integers,
  each of at most 2^53 in size, which a double holds exactly, so every file `save_smite` writes
  loads. Any other value (a whole `Float64`, a rational, `missing`) is an `ArgumentError` naming
  it, and nothing is written. SMITE has one pixel size, so a camera whose pixels are not uniform
  and square is an error; its edges must be `Float32` or `Float64` values or integers of at most
  2^53 in size.
- every metadata entry that is not an emitter column, except `SMLMio` and the loaders' own: `original_file`,
  `data_size`, `pixel_size`, `smite_defaulted_fields`, `smite_per_localization_fields`,
  `smite_row_frames`, `smite_row_photons`, `complex_fields_removed`, `complex_fields`,
  `original_emitter_count` and `removed_emitter_count`. Metadata keys must be MATLAB names: an
  ASCII letter, then up to 62 letters, digits or underscores. A Dict value needs string keys,
  each a MATLAB name. Otherwise `save_smite` throws an `ArgumentError` naming every offending
  key, before it writes anything. Each entry keeps its MATLAB class: a cell stays a cell (one
  of structs too), an array of Dicts stays an array of Dicts (which MAT 0.13 writes as a struct
  array and MAT 0.10 as a cell), and a MATLAB object read by MAT keeps its class. An array of
  strings of different lengths is written as a cell, since a MATLAB char array would pad them with
  blanks. Two things MAT cannot write are changed: an unfilled cell element, which MAT reads as
  an empty array it cannot write, is written as an empty double array, in a cell or a struct;
  and a tuple is written as the array it holds. Recent MAT versions read a MATLAB struct array
  or object as their own types (`MatlabStructArray`, `MatlabClassObject`), which are written as
  they are; one holding an unfilled cell element cannot be saved.
- `DriftX`, `DriftY` and `DriftZ` as the metadata holds them. SMITE has one row per frame and one
  column per dataset; when a loaded file's drift does not have the saved `n_frames` and `n_datasets`
  (after `merge_smld` of two files, whose result keeps the first file's metadata), `save_smite`
  warns. It cannot see a drift of the right size that belongs to only some of the localizations.
- SMITE's per-localization fields a loader kept, for the saved emitters' rows, so after a filter
  `PValue` still belongs to its localization. Each keeps its MATLAB class (SMITE's `IndSMD` is
  a cell, `ThreshFlag` uint32), except `Z` and `Z_SE`, which `load_smite_2d` keeps from a 3D
  file: on 2D emitters they are written as `z` and `σ_z` are, above, except that they may also
  hold complex values, as SMITE's fits give them (a 2D load does not screen `Z`), written as
  complex double; any other value is an `ArgumentError` naming the field and file row, and
  removing the field from the metadata saves without it. The file says `NDims` 3 when both are written and it has
  localizations, the loaded file's `Z` had values (SMITE writes `NDims` 2 for its own 3D fits)
  or the metadata's `NDims` is 3. `Z` and `Z_SE` in the metadata of data not loaded by SMLMio
  (built by hand, or loaded by SMLMData 0.7.1, which kept a 3D file's `Z` that way) are written
  the same way when they hold one value per emitter, in the order given, as 0.1.0 wrote them,
  so a save and a save of its load agree; with another count they are ordinary metadata. Such
  data carry no record of which localization each value belongs to (an `id` is not that: a
  join, a filter or frame connection keeps or reuses ids), so `save_smite` cannot check that
  order: it warns, naming every SMITE per-localization field (`Z`, `PValue`, ...) it writes
  from the metadata in the order given (not those it writes from the emitters, such as
  `FrameNum`, whose metadata values are not saved). Sorting, filtering or joining such data before saving misplaces those
  values; load the file with SMLMio first, whose row record lets `save_smite` check them. An
  emitter of data SMLMio loaded is taken to be the row its `id` names
  when its frame and photons equal that row's. The fields are written only when every emitter is
  such a row; for combined localizations (frame connection's combined output), changed frames or
  photons, or emitters joined from another file, they are dropped with a warning. Emitters from
  another file whose frame and photons equal a row of this file (constant simulated photons, for
  example) are not detected and get this file's values. A field replaced since loading that no
  longer has one value per file row is dropped with a warning too. These fields are written by
  row because `metadata["smite_per_localization_fields"]` lists them; deleting that list makes
  `save_smite` write them as ordinary metadata, and after a filter they then no longer match the
  localizations; with one value per emitter they are then written in the order given, with the
  warning above.
- a field SMITE stacks per localization that is not listed in
  `metadata["smite_per_localization_fields"]` (the file held it with other than one value per
  row, often one per dataset: `PValue`, `ThreshFlag`, `XBoxCorner`, ... in some older files; or
  it was added after loading) as it is, unless the saved localizations are as many as its
  values: then a load would take it for one value per localization, and it is dropped with a
  warning. To save such a field by row, list it there with one value per file row. This applies
  to data loaded from SMITE; metadata on other data is written as given.
- `Photons_SE`, `Bg_SE`, `DatasetNum` and `ConnectID` from the emitters' current values
  (`σ_photons`, `σ_bg`, `dataset`, `track_id`), so an edit since loading is saved. A field the
  loader replaced with its default (`NaN`, 1 or 0) because the file held it with another
  number of values than localizations (one per dataset, say) is saved as that default column
  unless edited; its raw values are not saved. A field the file left empty, listed in
  `metadata["smite_defaulted_fields"]` with its raw value empty in the metadata, whose emitters
  still all hold the default, is saved empty (an empty `ConnectID` stays empty). A field whose
  values the loader used as given, one per localization (even when that number equals the number
  of datasets), is saved from the emitters like any other. A field absent from the file loads as
  its default, with no raw value in the metadata, and is saved as the default column unless the
  emitters were edited.

Loading the saved file gives back the emitters' positions, uncertainties, photons, background,
frames, datasets and track ids, and `n_frames` and `n_datasets`. Frames, datasets, track ids and
the counts come back exactly when they fit Julia's native `Int` (always on 64-bit Julia; on
32-bit Julia a value above 2^31 - 1 or below -2^31, which `save_smite` can write, cannot be loaded). The other
values come back up to the precision the file stores: single when every value of the column is
`Float32` (and a `Float32` camera's pixel size), otherwise double. Positions go through SMITE's
pixels, `X = (x - x_edge) / pixel_size + 1`, and come back rounded to the nearest value the
file holds for `X`, so a position closer to such a value than the stored precision resolves
comes back as that value: with 0.1 µm pixels and the camera at 0, a single `x` of `1f-9` µm is
stored as `X = 1.0f0`, the camera's corner (x = 0), and loads as 0; the first pixel's center is
`X = 1.5`, x = 0.05 µm. It does not give back:

- `σ_xy`, and in 3D `σ_xz` and `σ_yz`: SMITE has no covariance fields; they load as 0.
- `id`: it loads as the row in the new file.
- the camera type: an sCMOS camera's calibration maps are not saved, and the file loads with an
  `IdealCamera` of the same pixels.
- a camera origin other than 0: SMITE has none, so `save_smite` warns, and the file loads with
  the camera at 0 and the positions moved by the same offset.

Example workflow:

```julia
using SMLMio
using SMLMCore: @filter, filter_roi
using Dates

smld = load_smite_2d(SmiteSMD("raw_data", "experiment1_Results.mat"))

# Positions are µm: keep bright localizations in a 10 µm square
bright = @filter(smld, photons > 1000)
roi = filter_roi(bright, (5.0, 15.0), (5.0, 15.0))

roi.metadata["analysis_date"] = string(Dates.now())
mkpath("processed_data")
save_smite(roi, "processed_data", "experiment1_processed_Results.mat")
```
