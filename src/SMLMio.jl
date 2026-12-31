"""
    SMLMio

File reading and writing for single-molecule localization microscopy (SMLM) data.

The emitters and cameras it reads and writes are SMLMCore's. The SMITE loaders return SMLMio's
[`SmiteSMLD`](@ref), an SMLMCore `AbstractSMLD`, and [`save_smite`](@ref) writes any SMLD of fit
emitters. Positions are in µm, as in SMLMCore.

# Formats
- SMITE, the lab's MATLAB package: [`SmiteSMD`](@ref) names a `.mat` file, [`load_smite_2d`](@ref)
  and [`load_smite_3d`](@ref) read it into a [`SmiteSMLD`](@ref), and [`save_smite`](@ref) writes
  one back. See [SMITE files](@ref).
- MIC and SMART raw camera files, HDF5 files of the lab's microscopes and the smart microscope:
  [`load_mic_h5`](@ref), [`load_mic_h5_block`](@ref), [`load_mic_h5_info`](@ref) and
  [`build_camera_from_mic_h5`](@ref) read MIC files, [`load_smart_h5`](@ref) and
  [`smart_h5_to_array`](@ref) SMART files, and [`detect_h5_format`](@ref) tells which a file
  is. These return no SMLDs: [`load_mic_h5`](@ref) returns an image stack and the block of each
  frame, [`load_mic_h5_block`](@ref) and [`load_smart_h5`](@ref) an image array,
  [`smart_h5_to_array`](@ref) an image array and the file's info, [`load_mic_h5_info`](@ref),
  [`load_mic_h5_calibration`](@ref), [`load_mic_h5_calibration_for_scmos`](@ref) and
  [`load_smart_h5_info`](@ref) a named tuple, [`build_camera_from_mic_h5`](@ref) a camera, and
  [`detect_h5_format`](@ref) a symbol. Images come as `[y, x]` then frame. See
  [MIC and SMART files](@ref).

# Example
```julia
using SMLMio

smd = SmiteSMD("path/to/data", "localizations.mat")
smld = load_smite_2d(smd)
mkpath("path/to/output")
save_smite(smld, "path/to/output", "copy.mat")
```
"""
module SMLMio

using HDF5: HDF5, Dataset, Group, attrs, h5open
using MAT: matopen, matwrite
using SMLMCore: AbstractCamera, AbstractEmitter, AbstractSMLD, Emitter2DFit, Emitter3DFit,
    IdealCamera, SCMOSCamera, emitter_ndims, get_pixel_sizes
using Statistics: mean, median

export SmiteSMD, SmiteSMLD, load_smite_2d, load_smite_3d, save_smite
export detect_h5_format, load_mic_h5, load_mic_h5_info, load_mic_h5_block,
    load_mic_h5_calibration, load_mic_h5_calibration_for_scmos, build_camera_from_mic_h5,
    load_smart_h5, load_smart_h5_info, smart_h5_to_array

include("smite/types.jl")
include("smite/loading.jl")
include("smite/saving.jl")
include("h5/common.jl")
include("h5/mic.jl")
include("h5/smart.jl")

end
