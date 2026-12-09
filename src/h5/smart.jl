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

Describe a SMART microscope file's frames without reading them.

# Arguments
- `filepath`: path to the SMART file

# Returns
A `NamedTuple` with fields:
- `filepath`: the path as given (a relative path stays relative)
- `width`, `height`, `nframes`: image size in pixels, `[y, x]` (`height` = rows = y,
  `width` = columns = x), and the number of frames
- `dtype`: element type of the stored images (`UInt16` in the smart microscope's files)
- `file_size_gb`: size of the file in GB

Throws an `ArgumentError` for an unknown `dimension_order` tag; a file without `Main/data` is
HDF5.jl's error, and a `Main/data` of fewer than three dimensions is an error.

# Limits
- Untagged data are taken as legacy `[x, y]`.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules.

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

Read frames of a SMART microscope file as `[y, x]` then frame.

# Arguments
- `filepath`: path to the SMART file
- `frame_range`: a range of frames (e.g. `1:1000`), one frame index (e.g. `5`), or `nothing`
  (the default) for every frame

# Returns
- `data::Array{T, 3}`: `(ny, nx, frames)` for a range or `nothing`; `Matrix{T}` `(ny, nx)` for
  one frame index. `T` is the dataset's stored element type, `UInt16` in the smart
  microscope's files.

Throws an `ArgumentError` for an unknown `dimension_order` tag; a file without `Main/data` or a
`frame_range` past the last frame is HDF5.jl's error.

# Limits
- Untagged data are taken as legacy `[x, y]`.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules.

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

Read the first frames of a SMART microscope file as `[y, x]` then frame, with the file's info,
by [`load_smart_h5_info`](@ref) and [`load_smart_h5`](@ref).

# Arguments
- `filepath`: path to the SMART file
- `max_frames`: read at most this many frames (default `nothing`, every frame; below 1, none)
- `verbose`: print the time the HDF5 read took (default `false`)

# Returns
- `data::Array{T, 3}`: `(ny, nx, frames)`, `T` the dataset's stored element type (`UInt16` in
  the smart microscope's files)
- `info::NamedTuple`: the file's info, as [`load_smart_h5_info`](@ref) returns it

Throws as [`load_smart_h5`](@ref) does, and errs on a `Main/data` of fewer than three dimensions.

# Limits
- Untagged data are taken as legacy `[x, y]`.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules.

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

    # No frames selected (a max_frames below 1): an empty stack, never an empty read, which
    # HDF5.jl 0.16.10 refuses.
    t1 = @elapsed data = if frame_range !== nothing && isempty(frame_range)
        Array{info.dtype}(undef, info.height, info.width, 0)
    else
        load_smart_h5(filepath, frame_range = frame_range)
    end
    verbose && println("    HDF5 read: $(round(t1, digits = 2))s")

    return data, info
end
