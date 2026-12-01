# SMART microscope HDF5 loader. The format page is docs/src/guide/h5.md.
#
# The SMART microscope stores data in HDF5 files with structure:
# - /Main/data: 3D array of camera data (UInt16 in the smart microscope's files; the readers
#   return whatever element type the dataset stores), stored `(ny, nx, frames)` for a `[y, x]`
#   `dimension_order` tag, `(nx, ny, frames)` for an `[x, y]` tag or no tag (legacy)
# - /Main/camera: Empty group (metadata elsewhere)
# - /Main/laser_XXX: Laser control data
# - /Main/stage_XXX: Stage position data
#
# Image layout (lab decision 0040, SMLMDocs `pixels.md`
# <https://JuliaSMLM.github.io/SMLMDocs.jl/dev/pixels/>): every loader returns images
# as `[y, x]` then frame. A dataset's stored layout comes from its `dimension_order`
# attribute; files without it (SMART files written before 2026-01-29) are legacy `[x, y]`
# and are converted once, at load.

"""
    load_smart_h5_info(filepath)

Load metadata about a SMART microscope HDF5 file without reading the full dataset. See
[MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).

Returns a NamedTuple with:
- filepath: the path as given to this function (a relative path stays relative)
- width, height, nframes: Image dimensions (`height` = rows = y, `width` = columns = x,
  whichever layout the file stores; see [`load_smart_h5`](@ref))
- dtype: Element type of the stored images (`UInt16` in the smart microscope's files)
- file_size_gb: Approximate file size in GB

# Example
```julia
info = load_smart_h5_info("path/to/smart_data.h5")
println("File contains ", info.nframes, " frames of ", info.height, " x ", info.width, " pixels")
```
"""
function load_smart_h5_info(filepath::AbstractString)
    return h5open(filepath, "r") do file
        data = file["Main/data"]
        dims = size(data)
        layout = _h5_layout(data, :xy)
        ny, nx = layout == :yx ? (dims[1], dims[2]) : (dims[2], dims[1])

        return (
            filepath = String(filepath),
            width = nx,
            height = ny,
            nframes = dims[3],
            dtype = eltype(data),
            file_size_gb = filesize(filepath) / 1.0e9,
        )
    end
end

"""
    load_smart_h5(filepath; frame_range=nothing)

Load image data from a SMART microscope HDF5 file, as `[y, x]` then frame.

The stored layout is read from the dataset's `dimension_order` attribute (`"y,x,frame"`,
`"y,x"`, `"y,x,z"`, `"HWN"`, `"HW"` load as stored; `"x,y,frame"`, `"x,y"`, `"x,y,z"` are
converted; any other value throws `ArgumentError`). A file without the attribute is legacy
`[x, y]` (written before 2026-01-29) and is converted once here: the rule works by absence,
so a file without the attribute is always taken as `[x, y]`. A file without `Main/data`
(a MIC file, say) is a `KeyError`, and a `frame_range` past the last frame an
`HDF5.API.H5Error`: see [`detect_h5_format`](@ref). See lab decision 0040,
[SMLMDocs `pixels.md`](https://JuliaSMLM.github.io/SMLMDocs.jl/dev/pixels/) and
[MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).

# Arguments
- `filepath`: Path to the HDF5 file
- `frame_range`: Optional range of frames to load (e.g., 1:1000), or a single frame
  index (e.g., 5), which returns that one frame as a `Matrix`. If nothing, loads
  all frames.

# Returns
- `data::Array{T, 3}`: Image data `(ny, nx, frames)` for a range or `nothing`;
  `Matrix{T}` `(ny, nx)` for a single frame index. `T` is the dataset's stored element type,
  `UInt16` in the smart microscope's files.

# Example
```julia
# Load all frames
data = load_smart_h5("data/experiment.h5")

# Load first 1000 frames
data = load_smart_h5("data/experiment.h5", frame_range=1:1000)

# Load a single frame
frame5 = load_smart_h5("data/experiment.h5", frame_range=5)
```
"""
function load_smart_h5(filepath::AbstractString; frame_range = nothing)
    return h5open(filepath, "r") do file
        data = file["Main/data"]
        layout = _h5_layout(data, :xy)

        raw = frame_range === nothing ? read(data) : data[:, :, frame_range]
        return layout == :yx ? raw : _to_yx(raw)
    end
end

"""
    smart_h5_to_array(filepath; max_frames=nothing, verbose=false)

Load SMART microscope data as an `[y, x]` array for SMLM processing.

Same layout rule as [`load_smart_h5`](@ref): `[y, x]` tags load unchanged, `[x, y]` tags
and untagged legacy files are converted once. Nothing is permuted twice. See
[MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).

# Arguments
- `filepath`: Path to the HDF5 file
- `max_frames`: Optional maximum number of frames to load
- `verbose`: print the time the HDF5 read took (default `false`)

# Returns
- `data::Array{T, 3}`: Image data `(ny, nx, frames)`, `T` the dataset's stored element type
  (`UInt16` in the smart microscope's files)
- `info::NamedTuple`: File metadata, as [`load_smart_h5_info`](@ref) returns it

# Example
```julia
data, info = smart_h5_to_array("data/experiment.h5", max_frames=1000)
println("Loaded ", size(data, 3), " frames of ", size(data, 1), " x ", size(data, 2), " pixels")
```
"""
function smart_h5_to_array(filepath::AbstractString; max_frames = nothing, verbose = false)
    info = load_smart_h5_info(filepath)

    frame_range = if max_frames === nothing
        nothing
    else
        1:min(max_frames, info.nframes)
    end

    t1 = @elapsed data = load_smart_h5(filepath, frame_range = frame_range)
    verbose && println("    HDF5 read: $(round(t1, digits = 2))s")

    return data, info
end
