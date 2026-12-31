# MIC (MATLAB Instrument Control) H5 format loader. The format page is docs/src/guide/h5.md.
# Structure varies:
#   Old format: Channel01/Zposition001/DataXXXX (Dataset directly)
#   New format: Channel01/Zposition001/DataXXXX/DataXXXX (Group with nested Dataset)
# With per-pixel calibration in Calibration/ group
#
# Image layout (lab decision 0040, SMLMDocs pixels.md): every loader returns images as
# [y, x] then frame and camera maps as (ny, nx). A dataset's stored layout is its
# `dimension_order` attribute; without it the file's writer decides: Metadata's `Writer`
# attribute starting "MicroscopeSeqSR" is [y, x], anything else is legacy MATLAB
# (MIC_SEQ_SRcollect) [x, y]. Legacy data and maps are converted together, once, here.

# The maps a camera calibration needs, in the Calibration group.
const _MIC_CALIBRATION_ENTRIES = ("Calibration/CCDOffset", "Calibration/CCDVar", "Calibration/Gain")

# Default stored layout of a MIC file's data when a dataset has no tag.
# `Version` is "SEQv2" for both writers, so only `Writer` tells them apart.
function _mic_default_layout(f)
    _h5_exists(f, "Metadata") || return :xy
    a = attrs(f["Metadata"])
    haskey(a, "Writer") && startswith(string(a["Writer"]), "MicroscopeSeqSR") && return :yx
    return :xy
end

# Whether the calibration entry `path` is there as a dataset: a group of that name is no map.
function _mic_calibration_entry(f, path)
    _h5_exists(f, path) || return false
    obj = f[path]
    try
        return obj isa Dataset
    finally
        close(obj)
    end
end

# Data block keys of a MIC file, `Data` and a number, in the order of their numbers: as text,
# Data10000 comes before Data9999. Any other name that starts with Data (a mean image `DataMean`,
# a copy `Data0001_old`) is no block of the recording and is left out, with a warning when `warn`
# (the caller) is given.
function _mic_data_keys(f; warn::Union{String, Nothing} = nothing)
    others = warn === nothing ? "" : _mic_left_out(f)
    isempty(others) || @warn "$warn: $others"
    blocks = filter(_mic_block_name, keys(f["Channel01/Zposition001"]))
    return sort!(blocks; by = k -> (parse(BigInt, k[5:end]), k))
end

_mic_block_name(k) = contains(k, r"^Data[0-9]+\z")

# The names `_mic_data_keys` leaves out, as text for a message; empty when there are none.
function _mic_left_out(f)
    others = filter(k -> startswith(k, "Data") && !_mic_block_name(k), keys(f["Channel01/Zposition001"]))
    isempty(others) && return ""
    return "leaving out $(join(repr.(sort!(others)), ", ")) (a data block is named Data and a number)"
end

# Validate the layout tag of every block (an unknown tag throws ArgumentError). Blocks
# that cannot be resolved are skipped here; the loaders warn about them.
function _mic_check_layouts(f, data_keys)
    default = _mic_default_layout(f)
    for dk in data_keys
        dset = try
            f[_resolve_data_path(f, dk)]
        catch e
            e isa InterruptException && rethrow()
            continue
        end
        _h5_layout(dset, default)
    end
    return nothing
end

# The dataset of data block `dk`, which holds images only as a 2-D (one frame) or 3-D dataset:
# any other rank is an ArgumentError. Errors from resolving the block pass through.
function _mic_block(f, dk::String)
    dset = f[_resolve_data_path(f, dk)]
    ndims(dset) in (2, 3) ||
        throw(ArgumentError("data block \"$dk\" is a $(ndims(dset))-D dataset, not images"))
    return dset
end

const _MicImageBlock = @NamedTuple{
    dset::Dataset, frames::Int, layout::Symbol, size::Tuple{Int, Int}
}

# Data block `dk` if it holds images (`_mic_block`): its dataset, frame count (1 for a 2-D
# block), stored layout (`default` when untagged) and [y, x] size. Otherwise `nothing`, after a
# warning naming `warn` (the caller) when it is given. A block whose size cannot be read is
# skipped like one whose rank cannot.
function _mic_image_block(f, dk::String, default::Symbol; warn::Union{String, Nothing} = nothing)
    dset, sz = try
        d = _mic_block(f, dk)
        d, size(d)
    catch e
        e isa InterruptException && rethrow()
        # Skip the block, but surface the loss: a silently dropped block otherwise shows up
        # only as a frame-count mismatch.
        warn === nothing || @warn "$warn: skipping unreadable data block \"$dk\"" exception = e
        return nothing
    end
    layout = _h5_layout(dset, default)   # outside the try: a bad tag is an error, not a skip
    yx = layout == :yx ? (sz[1], sz[2]) : (sz[2], sz[1])
    return _MicImageBlock((dset, get(sz, 3, 1), layout, yx))
end

# The blocks among `data_keys` that hold images, in order (`_mic_image_block`).
function _mic_image_blocks(f, data_keys; warn::Union{String, Nothing} = nothing)
    default = _mic_default_layout(f)
    blocks = _MicImageBlock[]
    for dk in data_keys
        b = _mic_image_block(f, dk, default; warn = warn)
        b === nothing || push!(blocks, b)
    end
    return blocks
end

# Resolved layout and [y, x] size of the file's data (its first block that holds images), or
# `(Writer rule, nothing)` when there is none. Only the tags of the blocks after that one are
# read (by `_mic_check_layouts`), not their ranks or sizes.
function _mic_data_layout_size(f)
    default = _mic_default_layout(f)
    _h5_exists(f, "Channel01/Zposition001") || return default, nothing
    data_keys = _mic_data_keys(f)
    _mic_check_layouts(f, data_keys)   # every block, not just the first readable one
    for dk in data_keys
        b = _mic_image_block(f, dk, default)
        b === nothing || return b.layout, b.size
    end
    return default, nothing
end

# Read an image dataset (any array) of a MIC file as [y, x(, frame)].
function _read_yx(f, obj; frame_range = nothing)
    raw = if frame_range === nothing
        read(obj)
    elseif ndims(obj) == 2
        # HDF5 cannot index a matrix with three indices. It is a one-frame block.
        block = reshape(read(obj), size(obj, 1), size(obj, 2), 1)
        block[:, :, frame_range]
    else
        obj[:, :, frame_range]
    end
    return _h5_layout(obj, _mic_default_layout(f)) == :yx ? raw : _to_yx(raw)
end

# Helper to resolve actual dataset path (handles both old and new H5 formats)
function _resolve_data_path(f, dk::String)
    base_path = "Channel01/Zposition001/$dk"
    obj = f[base_path]
    if obj isa Dataset
        # Old format: DataXXXX is the dataset directly
        return base_path
    elseif obj isa Group
        # New format: DataXXXX is a group containing DataXXXX dataset
        nested_path = "$base_path/$dk"
        if _h5_exists(f, nested_path) && f[nested_path] isa Dataset
            return nested_path
        end
    end
    throw(ArgumentError("Cannot find dataset for $dk"))
end

"""
    load_mic_h5_info(filepath) -> NamedTuple

Describe a MIC file's data blocks and calibration without reading any image data.

# Arguments
- `filepath`: path to the MIC file

# Returns
A `NamedTuple` with fields:
- `height`, `width`: image size in pixels, `[y, x]` (rows = y, columns = x)
- `n_frames`: frames over all blocks that hold images, as [`load_mic_h5`](@ref) returns them
- `n_blocks`: every data block, whether or not it holds images; the block numbers `1:n_blocks`
  of [`load_mic_h5_block`](@ref)
- `frames_per_block`: frames of each block that holds images, in the numbering of
  `dataset_indices` of [`load_mic_h5`](@ref)
- `has_calibration`: whether the file holds the three maps [`build_camera_from_mic_h5`](@ref)
  needs
- `file_size_gb`: size of the file in GB

Throws an `ArgumentError` for an unknown `dimension_order` tag on any block; a file without
`Channel01/Zposition001` is HDF5.jl's error.

# Limits
- Untagged data are taken as `[x, y]` unless the file's writer is the SeqSR PC's.
- Only `Channel01/Zposition001` is read.
- A block that holds no images is skipped with a warning, and so is an entry such as `DataMean`,
  whose name is not `Data` and a number.
- No pixels are read, so damaged pixels are not seen.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules.

# Example
```julia
info = load_mic_h5_info("path/to/mic_data.h5")
println(info.n_blocks, " blocks, ", info.n_frames, " frames of ", info.width, " x ", info.height)
```
"""
function load_mic_h5_info(filepath::AbstractString)
    return h5open(filepath, "r") do f
        data_keys = _mic_data_keys(f; warn = "load_mic_h5_info")
        _mic_check_layouts(f, data_keys)
        blocks = _mic_image_blocks(f, data_keys; warn = "load_mic_h5_info")
        frames_per_block = Int[b.frames for b in blocks]
        h, w = isempty(blocks) ? (0, 0) : first(blocks).size

        return (
            height = h,
            width = w,
            n_frames = sum(frames_per_block; init = 0),
            # every key, never only the blocks that hold images: SMLMAnalysis's
            # _resolve_file_sources passes 1:n_blocks to load_mic_h5_block
            n_blocks = length(data_keys),
            frames_per_block = frames_per_block,
            has_calibration = all(p -> _mic_calibration_entry(f, p), _MIC_CALIBRATION_ENTRIES),
            file_size_gb = filesize(filepath) / 1.0e9,
        )
    end
end

"""
    load_mic_h5_calibration(filepath) -> NamedTuple

Read a MIC file's camera calibration maps as stored, in SMITE's units, as `(ny, nx)` arrays.
[`load_mic_h5_calibration_for_scmos`](@ref) converts them to `SCMOSCamera`'s units.

# Arguments
- `filepath`: path to the MIC file

# Returns
A `NamedTuple` of `(ny, nx)` maps:
- `offset`: dark offset, ADU (`Calibration/CCDOffset`)
- `variance`: dark variance, ADU² (`Calibration/CCDVar`)
- `gain`: gain, ADU/e⁻ (`Calibration/Gain`)

Throws an `ArgumentError` for a missing map, a map that is not a 2-D dataset or not the data's
`(ny, nx)`, or an unknown `dimension_order` tag on any data block.

# Limits
- An untagged map takes the layout of the first data block that holds images.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules.
"""
function load_mic_h5_calibration(filepath::AbstractString)
    return h5open(filepath, "r") do f
        layout, dsize = _mic_data_layout_size(f)
        absent = filter(path -> !_h5_exists(f, path), _MIC_CALIBRATION_ENTRIES)
        notdata = filter(
            path -> !(path in absent) && !_mic_calibration_entry(f, path),
            _MIC_CALIBRATION_ENTRIES
        )
        if !isempty(absent) || !isempty(notdata)
            example = dsize === nothing ? "IdealCamera(1:width, 1:height, pixel_size)" :
                "IdealCamera(1:$(dsize[2]), 1:$(dsize[1]), pixel_size)"
            problems = String[]
            isempty(absent) || push!(problems, "missing entries: $(join(absent, ", "))")
            isempty(notdata) || push!(problems, "entries that are not datasets: $(join(notdata, ", "))")
            throw(
                ArgumentError(
                    "MIC file \"$filepath\" has no camera calibration; " *
                        "$(join(problems, "; ")). Build the camera yourself, for example " *
                        "$example (using the file's width and height), and pass it as camera."
                )
            )
        end
        function rmap(name)
            obj = f["Calibration/$name"]
            ndims(obj) == 2 || throw(   # before reading: a map of another rank may be large
                ArgumentError(
                    "Calibration/$name must be a 2-D map, but it is $(ndims(obj))-D " *
                        "$(size(obj)) in \"$filepath\""
                )
            )
            raw = read(obj)
            return _h5_layout(obj, layout) == :yx ? raw : _to_yx(raw)
        end
        offset = rmap("CCDOffset")
        variance = rmap("CCDVar")
        gain = rmap("Gain")
        want = dsize === nothing ? size(offset) : dsize
        for (name, m) in (("CCDOffset", offset), ("CCDVar", variance), ("Gain", gain))
            size(m) == want || throw(
                ArgumentError(
                    "Calibration/$name is $(size(m)) as [y, x] but the data is $want " *
                        "(ny, nx)"
                )
            )
        end
        return (offset = offset, variance = variance, gain = gain)
    end
end

"""
    load_mic_h5_calibration_for_scmos(filepath) -> NamedTuple

Read a MIC file's camera calibration maps, as [`load_mic_h5_calibration`](@ref) does, and
convert them from SMITE's units to those of SMLMCore's `SCMOSCamera`.

# Arguments
- `filepath`: path to the MIC file

# Returns
A `NamedTuple` of `(ny, nx)` `Float32` maps:
- `offset`: offset, ADU
- `readnoise`: read noise, e⁻ rms
- `gain`: gain, e⁻/ADU

Throws as [`load_mic_h5_calibration`](@ref) does, and passes on the conversion's errors (from
`sqrt` of a negative variance, say).

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the
conversion.
"""
function load_mic_h5_calibration_for_scmos(filepath::AbstractString)
    return _scmos_units(load_mic_h5_calibration(filepath))
end

function _scmos_units(cal)
    return (
        offset = Float32.(cal.offset),
        readnoise = Float32.(sqrt.(cal.variance) ./ cal.gain),
        gain = Float32.(1.0 ./ cal.gain),  # Invert gain to our convention
    )
end

# The camera maps, as `_scmos_units` gives them, with one gain at every good pixel: the mean of the
# stored gains (ADU/e-) within a factor of 2 of the median of the live ones (finite and above 0).
# The window cuts more of the low side: with symmetric noise of 20 % in the map the mean is 0.4 %
# high, with 30 % it is 3 % high (the inverse of the mean inverse is 4 % off at 20 % already). A
# live pixel outside the window is broken: with the one gain it would pull a fit, so its gain is 0,
# which marks it dead. Broken and dead pixels keep the read noise the map gives them.
function _one_gain(stored, filepath)
    gains = Float64.(stored.gain)
    live = isfinite.(gains) .& (gains .> 0)
    any(live) || throw(
        ArgumentError(
            "Calibration/Gain has no finite gain above 0 in \"$filepath\", so gain = :uniform " *
                "has no gain to take"
        )
    )
    middle = median(gains[live])
    good = live .& (middle / 2 .<= gains .<= 2 * middle)
    cal = _scmos_units(merge(stored, (gain = ifelse.(good, mean(gains[good]), gains),)))
    return merge(cal, (gain = ifelse.(live .& .!good, 0.0f0, cal.gain),))
end

"""
    build_camera_from_mic_h5(filepath; pixel_size, qe=1.0, gain=:map) -> SCMOSCamera

Build an `SCMOSCamera` from a MIC file's calibration maps, converted by
[`load_mic_h5_calibration_for_scmos`](@ref). Its per-pixel maps line up with the `[y, x]` images
of [`load_mic_h5`](@ref).

# Arguments
- `filepath`: path to the MIC file
- `pixel_size`: pixel size in µm (required)
- `qe`: quantum efficiency, 0 to 1 (default 1.0)
- `gain`: `:map` (default) takes each pixel's gain from the file's map; `:uniform` gives the
  pixels one gain, for a file whose map holds more measurement noise than real differences
  between pixels. It is the mean of the stored gains within a factor of 2 of the median of the
  live pixels (stored gain finite and above 0). A live pixel outside that range is marked dead
  with a gain of 0. The offset and the read noise in ADU stay per-pixel maps, and a pixel dead in
  the file keeps the map's values.

# Returns
An SMLMCore `SCMOSCamera`.

Throws as [`load_mic_h5_calibration`](@ref) does, throws an `ArgumentError` for another `gain`
and for `:uniform` with a map without a finite gain above 0, and passes on the errors of the
conversion (from `sqrt` of a negative variance, say) and of `SCMOSCamera`.

# Limits
- The pixel size is never read from the file.
- Nothing checks whether the gain map is good.
- The fit must leave out dead pixels, those whose gain in the camera is not finite and positive;
  GaussMLE does from version 0.5.0 on.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules,
and for how to tell whether a gain map does harm.

# Example
```julia
camera = build_camera_from_mic_h5("path/to/mic_data.h5"; pixel_size = 0.1)
one_gain = build_camera_from_mic_h5("path/to/mic_data.h5"; pixel_size = 0.1, gain = :uniform)
```
"""
function build_camera_from_mic_h5(
        filepath::AbstractString; pixel_size::Real, qe::Real = 1.0, gain = :map
    )
    gain === :map || gain === :uniform || throw(
        ArgumentError(
            "gain must be :map (the file's gain map) or :uniform (one gain for all pixels), " *
                "not $(repr(gain)). For a gain of your own, build an SCMOSCamera."
        )
    )
    stored = load_mic_h5_calibration(filepath)
    cal = gain === :map ? _scmos_units(stored) : _one_gain(stored, filepath)
    ny, nx = size(cal.readnoise)
    return SCMOSCamera(
        nx, ny, Float32(pixel_size), cal.readnoise;
        offset = cal.offset, gain = cal.gain, qe = Float32(qe)
    )
end

"""
    load_mic_h5_block(filepath, block_num::Int) -> Array{Float32,3} or Matrix{Float32}

Read one data block of a MIC file as `[y, x]` then frame.

# Arguments
- `filepath`: path to the MIC file
- `block_num`: the block, `1:n_blocks` of [`load_mic_h5_info`](@ref), counting every block in
  the order of their numbers (not an entry of `dataset_indices` of [`load_mic_h5`](@ref))

# Returns
`(ny, nx, frames)` as `Float32`; a block stored as a 2-D dataset is a `Matrix{Float32}`
`(ny, nx)`.

Throws an `ArgumentError` for a `block_num` out of range, a block that holds no images (a block
that is a link to nothing, or whose dimensions cannot be read, is HDF5.jl's error), or an unknown
`dimension_order` tag on any block; a file without `Channel01/Zposition001` is HDF5.jl's error.

# Limits
- Untagged data are taken as `[x, y]` unless the file's writer is the SeqSR PC's.
- Only `Channel01/Zposition001` is read.
- An entry such as `DataMean`, whose name is not `Data` and a number, is no block. Only
  [`load_mic_h5`](@ref) and [`load_mic_h5_info`](@ref) warn about one; here the error for a
  `block_num` out of range names it.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules.
"""
function load_mic_h5_block(filepath::AbstractString, block_num::Int)
    return h5open(filepath, "r") do f
        data_keys = _mic_data_keys(f)
        _mic_check_layouts(f, data_keys)

        if block_num < 1 || block_num > length(data_keys)
            others = _mic_left_out(f)
            throw(
                ArgumentError(
                    "Block $block_num out of range (1:$(length(data_keys)))" *
                        (isempty(others) ? "" : ", $others")
                )
            )
        end

        Float32.(_read_yx(f, _mic_block(f, data_keys[block_num])))
    end
end

"""
    load_mic_h5(filepath; max_frames=nothing, max_blocks=nothing, frame_range=nothing) -> images, dataset_indices

Read frames of a MIC file's data blocks into one `[y, x]` image stack, with the block of each
frame. Only the parts of blocks the selection overlaps are read.

# Arguments
- `filepath`: path to the MIC file
- `max_blocks`: keep the first `max_blocks` blocks (1 or more)
- `max_frames`: keep the first `max_frames` frames (0 or more)
- `frame_range`: frames to read within those limits, counted over the whole acquisition

# Returns
- `images`: `Array{Float32, 3}`, `(ny, nx, frames)`
- `dataset_indices`: `Vector{Int}`, the block of each frame, numbered among the blocks that
  hold images (the numbering of `frames_per_block` of [`load_mic_h5_info`](@ref), not the block
  numbers of [`load_mic_h5_block`](@ref))

Throws an `ArgumentError` for a `max_frames` or `max_blocks` out of range, an unknown
`dimension_order` tag on any block, or no selected block that holds images; a `frame_range` past
the selected frames is an error, and a file without `Channel01/Zposition001` is HDF5.jl's.

# Limits
- Untagged data are taken as `[x, y]` unless the file's writer is the SeqSR PC's.
- Only `Channel01/Zposition001` is read.
- A block that holds no images is skipped with a warning, and so is an entry such as `DataMean`,
  whose name is not `Data` and a number.
- The pixel size is not read.
- SMITE's positions of a recording the MATLAB software wrote have `x` and `y` exchanged relative
  to these images.
- Without `frame_range`, `max_frames` or `max_blocks`, the whole file is read into memory.

See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/) for the rules.

# Example
```julia
images, dataset_indices = load_mic_h5("path/to/mic_data.h5"; frame_range = 1:1000)
```
"""
function load_mic_h5(
        filepath::AbstractString;
        max_frames::Union{Int, Nothing} = nothing,
        max_blocks::Union{Int, Nothing} = nothing,
        frame_range::Union{UnitRange{Int}, Nothing} = nothing
    )
    max_frames === nothing || max_frames >= 0 ||
        throw(ArgumentError("max_frames must be 0 or more, got $max_frames"))
    max_blocks === nothing || max_blocks >= 1 ||
        throw(ArgumentError("max_blocks must be 1 or more, got $max_blocks"))
    return h5open(filepath, "r") do f
        # Find all data blocks
        data_keys = _mic_data_keys(f; warn = "load_mic_h5")

        # Validate every block's layout tag before any block is dropped
        _mic_check_layouts(f, data_keys)

        # Limit blocks if requested
        if max_blocks !== nothing
            data_keys = data_keys[1:min(max_blocks, length(data_keys))]
        end

        # The selected blocks that hold images; each other block is warned about and skipped
        blocks = _mic_image_blocks(f, data_keys; warn = "load_mic_h5")
        isempty(blocks) && throw(
            ArgumentError(
                "load_mic_h5: no selected data block of \"$filepath\" could be read " *
                    "($(length(data_keys)) selected)"
            )
        )
        n_frames_total = sum(b.frames for b in blocks)
        # Limit frames if requested
        n_to_load = max_frames === nothing ? n_frames_total : min(max_frames, n_frames_total)
        frames = frame_range === nothing ? (1:n_to_load) : frame_range
        checkbounds(Base.OneTo(n_to_load), frames)

        # Pre-allocate output, at the size of the first block
        h, w = first(blocks).size
        images = Array{Float32}(undef, h, w, length(frames))
        dataset_indices = Vector{Int}(undef, length(frames))

        # Load data blocks
        block_start = 1
        for (block_num, b) in enumerate(blocks)
            (isempty(frames) || block_start > last(frames)) && break
            block_end = block_start + b.frames - 1
            lo, hi = max(first(frames), block_start), min(last(frames), block_end)
            if lo <= hi
                local_frames = (lo - block_start + 1):(hi - block_start + 1)
                block_data = _read_yx(f, b.dset; frame_range = local_frames)
                dest = (lo - first(frames) + 1):(hi - first(frames) + 1)
                images[:, :, dest] = Float32.(block_data)
                dataset_indices[dest] .= block_num
            end
            block_start = block_end + 1
        end

        return images, dataset_indices
    end
end
