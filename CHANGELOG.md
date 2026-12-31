# Changelog

## 0.1.3 (unreleased)

Added:

- `build_camera_from_mic_h5` takes `gain = :uniform`, one gain for all pixels in place of the
  file's gain map, for a file whose map does not say how strongly each pixel answers to light: the
  camera evens out its pixels itself, or the map was measured on few frames. The gain is the mean of
  the map without its broken pixels, those more than a factor of 2 from the median; they get a read
  noise of `Inf`, which leaves them out of detection and fits. The offset and the read noise in ADU
  stay per-pixel maps. The default, `gain = :map`, gives the same camera as before. The guide says
  how to tell which to use ([MIC and SMART files](docs/src/guide/h5.md)).

## 0.1.2 (2026-12-25)

Changed:

- `load_mic_h5_info` counts a block stored as a 2-D dataset as one frame, without a warning. 0.1.1
  skipped it with a warning and left it out of `n_frames` and `frames_per_block`, although
  `load_mic_h5` reads it as one frame. The readers now accept the same blocks, so `n_frames` is
  the number of frames `load_mic_h5` returns for the whole file and entry `k` of
  `frames_per_block` is the number of those frames whose `dataset_indices` is `k`. See
  [MIC and SMART files](docs/src/guide/h5.md).
- Documentation: the guide [MIC and SMART files](docs/src/guide/h5.md) states each rule of the
  MIC and SMART readers once, and the readers' docstrings give their arguments, return values,
  errors and limits in short and link to it.

Fixed:

- Positions from SMITE files, and the positions `save_smite` writes, were half a pixel off in `x` and
  in `y`. SMITE's fit puts the camera's corner at (1, 1) and the center of the first pixel at
  (1.5, 1.5); 0.1.0 and 0.1.1 took (1, 1) as the center of the first pixel. The loaders now give
  `x = (X - 1) * PixelSize`, half a pixel less than before, and `save_smite` writes
  `X = (x - x_edge) / pixel_size + 1`, half a pixel more. Distances between localizations, the
  uncertainties and a save followed by a load do not change; positions on camera images do. A file
  0.1.0 or 0.1.1 saved from localizations made in Julia is recognized and read by the old rule, with
  a warning, so it loads as it was saved. Files in which those versions mixed SMITE's data and data
  made in Julia, and files of data made in Julia that MATLAB then saved again, can still load half a
  pixel off, some without a warning: the guide lists them
  ([SMITE files](docs/src/guide/smite.md)). A file this version saves loads half a pixel larger with
  0.1.0 and 0.1.1. `save_smite` now writes its version as a field `SMLMio` of the `SMD`. Checked
  against SMITE's own compiled fit on spots at known places, and on real recordings with their SMITE
  results.
- Documentation: for a recording the MATLAB software wrote, `x` and `y` of SMITE's results are
  exchanged relative to the images `load_mic_h5` returns; the guide now says so and how to look a
  localization up in the images ([SMITE files](docs/src/guide/smite.md)).
- `smart_h5_to_array` with a `max_frames` below 1 returns an empty `(ny, nx, 0)` stack of the
  file's element type without reading, as 0.1.1 said it does; with HDF5.jl 0.16.10 the read of no
  frames failed.
- With SMLMCore 0.1.1 and later, a SMITE file whose image size and pixel size give camera edges that
  cannot be represented (not finite, or rounding onto each other in `Float32`) is again SMLMio's
  `ArgumentError` naming the file, the image size and the pixel size, from the loaders and from
  `save_smite`. SMLMCore's `IdealCamera` throws an `InexactError` for such edges itself since 0.1.1,
  which reached the caller.
- `save_smite` saves a `Float32` camera cropped from a larger one. It took the pixel size from the
  first pixel's width, which away from 0 is off by the rounding of the edges, and could refuse
  the camera as "not uniform and square". It now takes SMLMCore's `get_pixel_sizes` along the axis
  with more pixels. A crop that saved before can be written with a slightly different `PixelSize`,
  closer to the camera's, and `X`, `Y` and their standard errors to match; for a whole
  `SCMOSCamera` the difference is at most rounding in the last digit or two, and a whole
  `IdealCamera` is written as before. SMLMio now needs SMLMCore 0.1.2.
- MIC data blocks are read in the order of their numbers. They were sorted as text, so in a file with
  `Data9999` and `Data10000`, or with numbers without leading zeros, blocks came in the wrong order
  without a warning.
- An image stored beside a MIC file's data blocks under a name such as `DataMean` or `Data0001_old` is
  no longer read as part of the recording. Every name that starts with `Data` was taken for a block, so
  a mean image became the last frame of the stack without a warning. Only `Data` and a number is a block
  now, for the calibration readers too; `load_mic_h5` and `load_mic_h5_info` warn about the others.
- `save_smite` writes an array of strings of different lengths in the metadata as a cell, so none is
  padded; with MAT 0.12 and later they came back padded with blanks to one length. A `SubString`
  (from `split`, say) is saved as a string; it stopped the save.
- `save_smite` warns when a loaded file's `DriftX`, `DriftY` or `DriftZ` does not have the saved
  data's frames and datasets, as after `merge_smld` of two files, which keeps the first file's drift.
- The mean photon count shown for a `SmiteSMLD` at the REPL is right for large tables of `Float32`
  emitters, and for `Float16` ones. It was summed in the emitters' own type: a million `Float32`
  emitters of 1000 photons showed 1007.8. The stored photons were right, and the loaders' emitters,
  which are `Float64`, were not affected.

## 0.1.1 (2026-12-01)

Added:

- Readers for raw camera files in HDF5, moved from SMLMAnalysis's main branch after its 0.2.0
  release (where its readers were last changed) with the same names, arguments and return values
  (a path may now be any string type): for MIC files (the lab's microscopes, written by the
  legacy MATLAB software or by the SeqSR PC's Julia package) `load_mic_h5`, `load_mic_h5_block`,
  `load_mic_h5_info`, `load_mic_h5_calibration`, `load_mic_h5_calibration_for_scmos` and
  `build_camera_from_mic_h5` (which returns SMLMCore's `SCMOSCamera`), and for SMART files (the
  smart microscope) `load_smart_h5`, `load_smart_h5_info` and `smart_h5_to_array`. The new page
  [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) documents the
  layouts, the blocks, the calibration units, the errors and the limits.
- Differences from the registered SMLMAnalysis 0.2.0, the first two already in SMLMAnalysis's
  main branch: `load_mic_h5` takes `frame_range` (a `UnitRange`, counting frames over the whole
  acquisition, selecting within the `max_frames` and `max_blocks` limits) and reads only the part
  of each block it needs, and a block with no frames no longer ends the read early (0.2.0 left
  the frames after it uninitialized); `load_mic_h5_calibration`,
  `load_mic_h5_calibration_for_scmos` and `build_camera_from_mic_h5` on a file without the
  `Calibration` maps throw an `ArgumentError` naming the missing entries where 0.2.0 gave an
  error from HDF5.jl; in `load_mic_h5`, a `max_frames` below 0 or a `max_blocks` below 1 is an
  `ArgumentError` naming the keyword (0.2.0: an `ArgumentError` about array dimensions for a
  negative `max_frames`, a `BoundsError` for a `max_blocks` of 0 or below; SMLMAnalysis's main
  branch returns an empty stack for a negative `max_frames`); `load_mic_h5` with no readable block
  among the selected ones (`max_blocks = 1` and an unreadable first block, say) throws an
  `ArgumentError` saying so (0.2.0: a `BoundsError`); the calibration readers throw an
  `ArgumentError` naming a map that is not 2-D, also in a file with no data block.
  `smart_h5_to_array` with a negative `max_frames` still returns an empty stack, as in 0.2.0.
- `detect_h5_format(path)` returns `:smart` for a file with `Main/data` and `:mic` for one with
  `Channel01/Zposition001`: SMLMAnalysis's internal format check, made public. The internal check
  looks for `Main/data` first and stops when it finds it; when its lookup reached an object that
  is not a group (a dataset or a committed datatype) or a link to nothing at `Main` or
  `Channel01` (`Main` itself, or `Channel01` in a file without `Main/data`), it threw a
  `MethodError` or an error from HDF5.jl. Such a file is now judged by
  its other path, or is an `ArgumentError`; a file with `Main/data` is `:smart` whatever
  `Channel01` is, as before. A link to nothing at `Main/data` or `Channel01/Zposition001` still
  counts as the name being there, as in the internal check.
- Two fixes made in the move, each with a test that fails on SMLMAnalysis's code:
  `has_calibration` of `load_mic_h5_info` is true only when the `Calibration` group holds
  `CCDOffset`, `CCDVar` and `Gain` as datasets (an empty group reported true, and
  `build_camera_from_mic_h5` then failed; so did one of the three that is a group); and `load_mic_h5_block` on a block that resolves to no dataset (a block group
  that holds no dataset of its name, or a block name that is neither a group nor a dataset), and
  `detect_h5_format` on a file in which both lookups finish and find neither path, throw
  `ArgumentError` where they
  threw `ErrorException` (`load_mic_h5` and `load_mic_h5_info` skip such a block with
  a warning, as before; a block that is itself a link to nothing is an error from HDF5.jl in
  `load_mic_h5_block`, as before).
- HDF5 is a direct dependency, `HDF5 = "0.16.10, 0.17"`. The readers use `attrs` and read an
  attribute's value through it; HDF5.jl before 0.16.10 has no `attrs`, and its `attributes`
  returns the attribute, not its value, so the layout tags were not read there. MAT's lower
  bound is raised from 0.10 to 0.10.3, the first MAT that works with HDF5.jl 0.16: MAT 0.10.0
  and 0.10.1 do not allow it, and 0.10.2 allows it but uses names HDF5.jl 0.16 deprecated, which
  make two of SMLMio's log tests fail. An environment held at MAT 0.10.0 to 0.10.2 or HDF5.jl
  before 0.16.10 gets SMLMio 0.1.0 from `Pkg.add`, without the readers and these fixes, not an
  error; update MAT and HDF5.jl to get 0.1.1. (MAT 0.10.3 prints "could not import HDF5.exists into
  MAT" once when it is precompiled with HDF5.jl 0.16; it is harmless.)

Changed:

- `save_smite` saves the values SMITE files and the lab's packages hold, and refuses anything
  else with one `ArgumentError` naming the field, the emitter (or file row), the value and its
  type, before anything is written. Emitter values (`x`, `y`, `z`, `photons`, `bg` and their
  uncertainties) must be `Float32` or `Float64`; `frame`, `dataset`, `track_id`, `n_frames` and
  `n_datasets` integers of at most 2^53 in size; camera edges `Float32` or `Float64` values or
  such integers. Metadata `Z` and `Z_SE` written as coordinates may also hold complex singles
  and doubles, as SMITE's fits give them. 0.1.0 wrote integer and complex emitter values (MAT
  refused `Float16` and `BigFloat` ones), and saved 3D data whose `z` was not `Float32` or
  `Float64` (`missing`, `Float16`) without `Z`, with a warning; each is now an error.
- `save_smite` writes the new file in full beside the old one, in the same folder, and renames
  it over the old one, so the name holds the old file or the whole new one. 0.1.0 wrote a
  temporary file and copied it into the existing file in place, so an error during the copy (a
  full disk, a file size limit, a lost share, an interruption) left the file partly written, a
  write cut short without an error reported success, saves running at once could share one
  temporary file (named from the process id and the clock), and with HDF5 file locking on,
  replacing a file another program had open emptied it. Now, by the operation that fails: creating
  the new file beside the old one fails as an `ArgumentError` (a full disk, or a folder that
  refuses a new file), or as `save_smite`'s own error when it finds no unused name; writing it
  fails with MAT's or HDF5.jl's error. Either leaves the old file as it was, and a program
  reading the old file goes on reading it. A rename that fails keeps the new file, complete, and
  names it in an `ErrorException` from `save_smite`; an interrupted rename warns, naming the
  kept file, and passes the interrupt on. The old file may be changed by then:
  on the lab's network share (CIFS) a file another program has open cannot be replaced, and the
  share then deletes the old file, so the name can hold neither file and the kept file holds the
  data; on NFS a rename can complete and still report an error, which leaves the new contents
  at the target and no kept file, and the error says the save may have completed and names the
  path to check. Saves running at once each write a whole file. The saved file is a new file: it
  is owned by whoever saves and has the folder's usual mode for a new file (0.1.0 kept the old
  file's owner, mode and hard links), and a save needs permission to create a file in the folder
  and room for the new file beside the old one. 0.1.0's check of free space before a save is
  gone; a full disk now fails at the operation above that meets it.

Fixed in 0.1.0's SMITE I/O; each fix has a test that fails without it:

- Scalar fields were converted to `Float64` before they were checked. A complex `NFrames`,
  `NDatasets`, `XSize`, `YSize` or `PixelSize` loaded as its real part, counts above 2^53 were
  rounded, and a MATLAB single `PixelSize` gave an `IdealCamera{Float64}` (SMLMData 0.7.1 gave
  an `IdealCamera{Float32}`). Each is now checked as stored, and counts load exactly. A single
  `PixelSize` gives an `IdealCamera{Float32}` again (any other pixel size a `Float64` camera),
  and `save_smite` writes a `Float32` camera's `PixelSize` as single, so the file loads back
  with the same camera; a `Float32` pixel size whose camera edges overflow or round onto each
  other, or a pixel size that is not finite, is an `ArgumentError`. `XSize`
  and `YSize` must be whole numbers of at least 1 (0 or below loaded a camera with no pixels),
  `NFrames` and `NDatasets` whole numbers of at least 0; a value with a non-zero imaginary part,
  text or several values is an `ArgumentError` naming the field, and a `pixel_size` passed to
  the loader no longer stands in for a `PixelSize` of several values or text. A `FrameNum`,
  `DatasetNum` or `ConnectID` value too large for an `Int` is an `ArgumentError`, not an
  `InexactError`. In 3D, `ZSize` (which SMITE does not write) now stays in the metadata, so a
  save and load keeps it, and is never an error: one whole number of at least 0 that fits an
  `Int` is appended to `data_size`, anything else is only kept (0.1.0 refused a `ZSize` that was
  not whole).
- `save_smite` wrote `n_frames`, `n_datasets` and each emitter's `frame`, `dataset` and
  `track_id` as doubles without checking them, so a value a double cannot hold exactly was saved
  rounded, and values the loaders refuse (a negative `n_frames`, a frame of 2.5) were written.
  Each must now be an integer of at most 2^53 in size, which a double holds exactly, with
  `n_frames` and `n_datasets` at least 0. Any other value, a whole `Float64` or a rational
  included, is an `ArgumentError` naming it, and nothing is written.
- The loaders refused a per-localization field stored as a MATLAB cell of numbers (MAT reads it
  as an array of `Any`), which SMLMData 0.7.1 loaded: "Photons is not numeric". Such a field
  now loads as a numeric column, each value checked and converted as stored, so an integer
  frame or track id in a cell is never rounded. An optional field (`Photons_SE`, `Bg_SE`,
  `DatasetNum`, `ConnectID`) holding something other than numbers, text included, is an
  `ArgumentError` naming it, where it failed later with a `MethodError` or, for text, loaded
  as a column of defaults. Empty text, which MAT 0.10 and 0.11 read for an empty MATLAB char
  field (`''`), is made an empty array in SMITE's own fields as the file is read, so it is an
  empty field everywhere, as an empty array is (other fields keep their text); an empty
  `ConnectID` is written back empty when it is listed in `metadata["smite_defaulted_fields"]`
  and every emitter's `track_id` is still 0, and is otherwise written from the emitters.
- `save_smite` of emitters of `Float32` and `Float64` together (a `Union` element type) wrote
  `Photons`, `Bg`, their errors and `Z`, `Z_SE` as MATLAB cells, which MAT makes of a vector of
  mixed types, so `load_smite_3d` refused its own file; a 3D file with such cells, loaded in 2D
  and saved, kept its cell `Z`. A column of all `Float32` is now written as single and any
  other as double. Positions in SMITE's pixels are computed in `Float64` from the written pixel
  size, where a `Float32` camera rounded them, and each finite one must be finite in pixels;
  `save_smite` refuses a camera whose edges are not, within a thousandth of a pixel, those its
  loaders rebuild from the written pixel size (the check rounded in the camera's own type, so a
  `Float32` camera far from the origin passed and loaded back with other edges), or that they
  could not build back (no pixels along an axis, a pixel size that is not finite as written,
  `Float32` edges that round onto each other). 3D data whose `z` mixes `Float32` and `Float64`
  save their `Z` instead of
  dropping it. `Z` and `Z_SE` kept in the metadata by `load_smite_2d` are written the same way
  for 2D emitters (complex values too, as SMITE's fits give them, written as complex double), as
  are metadata `Z` and `Z_SE` with one value per emitter on data not loaded
  by SMLMio (built by hand, or loaded by SMLMData 0.7.1), in the order given, as 0.1.0 wrote
  them, so a save and a save of its load agree. Such data carry no record of which localization
  each value belongs to, so `save_smite` now warns, naming every SMITE per-localization field it
  writes from the metadata in the order given (a sort, filter or join before saving would
  misplace them);
  the file says `NDims` 3 when both are written and it has localizations, its `Z` had values
  (SMITE writes `NDims` 2 for its 3D fits) or the metadata's `NDims` is 3. Every other
  per-localization field keeps its MATLAB class (SMITE's `IndSMD` stays a cell); an unfilled
  cell element, which MAT reads as an array it cannot write, is written as an empty double
  array (0.1.0 failed to save such a file), in a cell or a struct-valued field too, and a tuple
  in the metadata is written as the array it holds (MAT 0.10 refused it). Other metadata keeps
  its MATLAB class as in 0.1.0: a cell of structs stays a cell, an array of Dicts an array of
  Dicts (a struct array with MAT 0.13, a cell with MAT 0.10), and a MATLAB object its class. A MATLAB struct array or object that recent MAT versions
  read as their own types (`MatlabStructArray`, `MatlabClassObject`) is written as it is, so one
  holding an unfilled cell element still cannot be saved.
- `load_smite_2d` warned that it leaves `Z` out only for a file marked `NDims` 3, but SMITE marks
  its own 3D fits `NDims` 2; it now warns when `Z` and `Z_SE` hold one number per localization.

## 0.1.0 (2026-11-16)

- Created from SMLMData 0.7.1's SMITE I/O: `SmiteSMD`, `SmiteSMLD`, `load_smite_2d`,
  `load_smite_3d`, and `save_smite`, with git history kept.
- Depends on SMLMCore and MAT; requires Julia 1.10 or later (SMLMCore's floor).
- Weak dependency on SMLMData >= 0.7.2 guards against two copies of each type
  beside pre-split SMLMData: an environment that holds SMLMData 0.7.1 or earlier cannot add
  SMLMio.

Fixed relative to SMLMData 0.7.1. The positions, optional-field, empty-result, save-and-load
and filter-then-save fixes were reproduced on real SMITE results files first; the others were
found by reading SMITE's code or by review, and each has a test that fails without it:

- Positions: SMITE stores `X`, `Y`, `X_SE`, `Y_SE` in pixels with (1, 1) the center of the
  top-left pixel. The loaders kept them as microns (every file loaded 1/PixelSize times too large,
  outside its camera); they now load `x = (X - 0.5) * PixelSize`, `σ_x = X_SE * PixelSize`, and
  `save_smite` writes the inverse. `Z` and `Z_SE` are microns in both and unchanged.
- Files whose `Photons_SE` and `Bg_SE` hold one value per dataset or are empty, or whose
  `ConnectID` is empty, crashed with a `BoundsError`. Those fields now load
  as `NaN` (and `ConnectID` as 0, `DatasetNum` as 1), raw values kept in the metadata and listed
  in `metadata["smite_defaulted_fields"]`; a non-empty field of the wrong length warns. A
  required field of the wrong length is an `ArgumentError` naming it. Row-vector SMDs load every
  localization, not only the first.
- Pixel size: a file without `PixelSize` silently loaded at 0.1 µm per pixel. The loaders now
  take a `pixel_size` keyword for such files and throw without one; a `pixel_size` that differs
  from the file's is an error.
- Results without localizations (`XSize`, `YSize` empty) failed with a `MethodError`; they now
  throw an `ArgumentError` naming the missing image size.
- `load_smite_3d` required a `ZSize` field that SMITE never writes.
- `save_smite` files could not be read back (no `XSize`, `YSize`, `PixelSize`; the loaders'
  `data_size` and `pixel_size` written as SMD fields). It now writes those from the camera, and
  `NDims`, and skips the loaders' own metadata; a camera whose pixels are not uniform and square
  is an `ArgumentError`. `save_smite` takes any `AbstractSMLD`, not only a `SmiteSMLD`.
- After a filter, or complex screening at load, `save_smite` wrote the SMD fields kept in
  metadata (`PValue`, `LogLikelihood`, ...) unchanged next to fewer localizations, so they
  belonged to other localizations. The loaders list SMITE's per-localization fields (catSMD's
  list) in `metadata["smite_per_localization_fields"]` and record each row's frame and photons;
  `save_smite` writes those fields by each emitter's file row (`id`) when every emitter is still
  its row (its frame and photons equal that row's), and otherwise (combined localizations such
  as frame connection's combined output, changed frames or photons, another file's emitters)
  drops them with a warning. Emitters from another file whose frame and photons equal a row of
  this file (constant simulated photons, for example) are not detected and get this file's
  values.
- Some older SMITE files hold `PValue`, `ThreshFlag`, `XBoxCorner` or `YBoxCorner` with one value
  per dataset. Saved with as many localizations as values, `save_smite` wrote them where a load
  (and SMITE) took them for one value per localization; such a field is now dropped with a
  warning in that case.
- `save_smite` wrote the loaders' own metadata (`original_file`, `complex_*`) into the file, and
  loading it back reported the earlier file's name and complex screening. The loaders' entries
  are now never saved and never taken from a file.
- `save_smite` wrote counts and indices (`FrameNum`, `DatasetNum`, `ConnectID`, `NFrames`,
  `NDatasets`) as MATLAB int64; most SMITE results files hold doubles, and MATLAB integer
  arithmetic rounds. They are now doubles. Optional fields the file left empty and nobody has set
  since loading are saved empty (an empty `ConnectID` stays empty).
- The loaders left the file open when reading it failed, and a file without the variable gave a
  bare `KeyError`; the file is now closed on any error and a missing variable is an
  `ArgumentError` naming it.
- `load_smite_2d` on a 3D file now warns that it leaves out `Z`; a camera whose first edge is
  not at 0 now warns on save, since SMITE has no origin.
- `save_smite` threw from inside MAT for a metadata key that is not a MATLAB name or a Dict value
  with non-string keys, after MAT had truncated the target, so saving over an existing file
  destroyed it. It now checks every key (every nested Dict's and struct array's too) first and
  throws one `ArgumentError` naming all offending keys. The file is written in full to a
  temporary file before the target is touched and then copied into place, so a save that fails
  while writing leaves an existing file as it was (it keeps its owner, permissions and links);
  only an error during the final copy, such as a full disk, can leave it partly written, and the
  error then says the file is incomplete and to save again. A
  missing folder, a folder at the target, a symlink to nothing, a name that is no file, an
  existing file that may not be written and too little free space to rewrite one are
  `ArgumentError`s before anything is written.
- A `FrameNum`, `DatasetNum` or `ConnectID` that is not a whole number threw `InexactError`; it
  is now an `ArgumentError` naming the field (`DatasetNum` and `ConnectID` are checked on the
  loaded rows only). So are `XSize`, `YSize`, `NFrames`, `NDatasets` and `ZSize`. An SMD whose
  `NFrames` or `NDatasets` holds a list of values was reported as having none; the error now says
  how many values the file holds.
- `SmiteSMD` and `save_smite` take any string type for paths (a `SubString`, for example), not
  only `String`. `SmiteSMD` shows its whole folder path, so its compact form reads as the
  constructor call that rebuilds it.
- Documentation: `n_frames` is frames per dataset; `save_smite` needs fit emitters
  (`Emitter2DFit` or `Emitter3DFit`); `σ_xz` and `σ_yz` are not saved either; the file holds an
  `SMD` in SMITE's layout, which the loaders read, and no `SMF`, so SMITE tools that also load
  `SMF` need one from the original results file.
