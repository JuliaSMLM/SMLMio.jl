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

# Sorted data block keys of a MIC file.
function _mic_data_keys(f)
    zpos = f["Channel01/Zposition001"]
    return sort([k for k in keys(zpos) if startswith(k, "Data")])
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

# Resolved layout and [y, x] size of the file's data (its first readable block), or
# `(Writer rule, nothing)` when there is none.
function _mic_data_layout_size(f)
    default = _mic_default_layout(f)
    _h5_exists(f, "Channel01/Zposition001") || return default, nothing
    data_keys = _mic_data_keys(f)
    _mic_check_layouts(f, data_keys)   # every block, not just the first readable one
    for dk in data_keys
        dset = try
            f[_resolve_data_path(f, dk)]
        catch e
            e isa InterruptException && rethrow()
            continue
        end
        ndims(dset) in (2, 3) || continue   # no image: skipped, as the loaders do
        layout = _h5_layout(dset, default)
        sz = size(dset)
        return layout, layout == :yx ? (sz[1], sz[2]) : (sz[2], sz[1])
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

Get info about MIC H5 file without loading all data. Dimensions follow the lab image
layout (`[y, x]`; legacy MATLAB files are recognized, see [`load_mic_h5`](@ref)). See
[MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).

Returns NamedTuple with fields:
- height, width: image dimensions (rows = y, columns = x)
- n_frames: total frames across all blocks
- n_blocks: number of data blocks (datasets) the file holds, readable or not; the block
  numbers `1:n_blocks` of [`load_mic_h5_block`](@ref) address them in order
- frames_per_block: Vector of frame counts per block this function can read (shorter than
  `n_blocks` when a block is skipped; a 2-D block is skipped here, see below)
- has_calibration: whether the `Calibration` group holds all of `CCDOffset`, `CCDVar` and
  `Gain` as datasets (the maps [`build_camera_from_mic_h5`](@ref) needs); an empty or partly
  filled group, or one of the three that is a group, gives `false`; other entries do not matter
- file_size_gb: size of the file in GB

Only the first channel and z position (`Channel01/Zposition001`) is read. A data block that
cannot be resolved to a dataset, or whose dimensions cannot be read, or that is not a 3-D dataset,
is skipped with a warning (a block stored as a 2-D dataset, one frame, is one of these: its dimensions have no frame
count, so it is not counted here although [`load_mic_h5`](@ref) reads it as one frame, so
`n_frames` and `frames_per_block` here leave out frames that `load_mic_h5` returns); an unknown
`dimension_order` tag on any block throws an `ArgumentError`. A file without
`Channel01/Zposition001` (a SMART file, say) is an error from HDF5.jl: see
[`detect_h5_format`](@ref).

# Example
```julia
info = load_mic_h5_info("path/to/mic_data.h5")
println(info.n_blocks, " blocks, ", info.n_frames, " frames of ", info.width, " x ", info.height)
```
"""
function load_mic_h5_info(filepath::AbstractString)
    return h5open(filepath, "r") do f
        # Find data blocks
        data_keys = _mic_data_keys(f)
        _mic_check_layouts(f, data_keys)

        # Count frames and get size
        n_frames = 0
        h, w = 0, 0
        frames_per_block = Int[]

        for dk in data_keys
            try
                data_path = _resolve_data_path(f, dk)
                dset = f[data_path]
                ndims(dset) in (2, 3) || throw(
                    ArgumentError("data block \"$dk\" is a $(ndims(dset))-D dataset, not frames")
                )
                sz = size(dset)
                # the image size comes from the first block with one, 2-D or 3-D; a 2-D block
                # (one frame) has no frame count here and is skipped below, as documented
                if h == 0
                    yx = _h5_layout(dset, _mic_default_layout(f)) == :yx
                    h, w = yx ? (sz[1], sz[2]) : (sz[2], sz[1])
                end
                ndims(dset) == 3 || throw(
                    ArgumentError("data block \"$dk\" is a 2-D dataset (one frame), with no frame count")
                )
                n_frames += sz[3]
                push!(frames_per_block, sz[3])
            catch e
                e isa InterruptException && rethrow()
                # Skip blocks without valid data, but surface the loss — a silently
                # dropped block otherwise shows up only as a frame-count mismatch.
                @warn "load_mic_h5_info: skipping unreadable data block \"$dk\"" exception = e
                continue
            end
        end

        return (
            height = h,
            width = w,
            n_frames = n_frames,
            # n_blocks must be the RAW key count, not the readable count: downstream
            # (_resolve_file_sources → load_mic_h5_block) addresses blocks by their
            # ordinal in this same sorted `data_keys` list, so `1:n_blocks` has to line
            # up with it. `frames_per_block` (readable only) may therefore be shorter;
            # an unreadable block is surfaced by the @warn above rather than by shrinking
            # the count (which would misalign block ordinals and silently load the wrong
            # dataset).
            n_blocks = length(data_keys),
            frames_per_block = frames_per_block,
            has_calibration = all(p -> _mic_calibration_entry(f, p), _MIC_CALIBRATION_ENTRIES),
            file_size_gb = filesize(filepath) / 1.0e9,
        )
    end
end

"""
    load_mic_h5_calibration(filepath) -> NamedTuple

Load raw calibration data from a MIC H5 file, in SMITE's stored units (unconverted).

Returns NamedTuple with (offset, variance, gain) as 2D `(ny, nx)` arrays. A map's own
`dimension_order` wins; an untagged map takes the layout of the first data block that
resolves to a 2-D or 3-D dataset (that block's tag, else the `Writer` rule of [`load_mic_h5`](@ref)),
even when that block is tagged `[y, x]` and the file's writer is a legacy one; a file with no
data block uses the `Writer` rule. Legacy `[x, y]` maps are converted once. Throws
`ArgumentError` if required calibration entries are missing (or are not datasets), a map is
not 2-D, or a map is not `(ny, nx)` of the data.
- `offset`: per-pixel dark offset, ADU
- `variance`: per-pixel dark variance, ADU² (`Calibration/CCDVar`)
- `gain`: per-pixel gain as STORED, ADU/e⁻ (SMITE convention: camera counts =
  gain × photoelectrons + offset; photoelectrons are the detected photons, that is photons
  times the quantum efficiency)

Use [`load_mic_h5_calibration_for_scmos`](@ref) to convert these to SCMOSCamera's units.
A file without the maps, or with an empty `Calibration` group, throws an `ArgumentError`
naming the missing entries. See
[MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).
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

Load calibration data and convert from SMITE's stored units to SCMOSCamera's convention.
Maps are `(ny, nx)`, see [`load_mic_h5_calibration`](@ref).

Returns NamedTuple with:
- `offset`: per-pixel offset, ADU (the stored value, in ADU, converted to `Float32`)
- `readnoise`: per-pixel readnoise, e⁻ rms = `sqrt(variance) / gain_stored` (SMITE converts
  read noise variance from ADU² to e⁻² via `CCDVar ./ Gain.^2`; this is the rms of that)
- `gain`: per-pixel gain, e⁻/ADU = `1 / gain_stored` (inverted from the stored ADU/e⁻ value)
"""
function load_mic_h5_calibration_for_scmos(filepath::AbstractString)
    cal = load_mic_h5_calibration(filepath)
    return (
        offset = Float32.(cal.offset),
        readnoise = Float32.(sqrt.(cal.variance) ./ cal.gain),
        gain = Float32.(1.0 ./ cal.gain),  # Invert gain to our convention
    )
end

"""
    build_camera_from_mic_h5(filepath; pixel_size, qe=1.0) -> SCMOSCamera

Build an SCMOSCamera from MIC H5 per-pixel calibration data: offset (ADU), readnoise
(e⁻ rms), and gain (e⁻/ADU), converted from the file's stored units by
`load_mic_h5_calibration_for_scmos`.

The camera's per-pixel maps are `(ny, nx)` and line up with `[y, x]` images from
[`load_mic_h5`](@ref) (lab image layout, SMLMDocs `pixels.md`).

Pixel size is never read from the file, whatever the file stores: it must be provided, and
so must the QE unless it is 1. A file without all three maps as datasets (see `has_calibration` of
[`load_mic_h5_info`](@ref)), or with a map that is not 2-D, throws an `ArgumentError`. See
[MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).

# Arguments
- `filepath`: Path to MIC H5 file with Calibration/ group
- `pixel_size`: Pixel size in μm (required)
- `qe`: Quantum efficiency 0-1 (default: 1.0)

# Example
```julia
camera = build_camera_from_mic_h5("path/to/mic_data.h5"; pixel_size = 0.1)
```
"""
function build_camera_from_mic_h5(filepath::AbstractString; pixel_size::Real, qe::Real = 1.0)
    cal = load_mic_h5_calibration_for_scmos(filepath)
    ny, nx = size(cal.readnoise)
    return SCMOSCamera(
        nx, ny, Float32(pixel_size), cal.readnoise;
        offset = cal.offset, gain = cal.gain, qe = Float32(qe)
    )
end

"""
    load_mic_h5_block(filepath, block_num::Int) -> Array{Float32,3} or Matrix{Float32}

Load a single data block from MIC H5 file as `(ny, nx, frames)`, `[y, x]` (same layout
rule as [`load_mic_h5`](@ref)). block_num is 1-indexed and counts every data block of
`Channel01/Zposition001` in sorted order, readable or not, as `n_blocks` of
[`load_mic_h5_info`](@ref) does: it is not an entry of `dataset_indices` of
[`load_mic_h5`](@ref) once a block has been skipped there. Throws an `ArgumentError` for a
`block_num` out of range or a block that is a dataset of neither two nor three dimensions, and
an error for a block that cannot be read (where `load_mic_h5` warns and skips a block it cannot
resolve or whose dimensions it cannot read). A block stored
as a 2-D dataset (one frame) is returned as a `Matrix`, `(ny, nx)`.
"""
function load_mic_h5_block(filepath::AbstractString, block_num::Int)
    return h5open(filepath, "r") do f
        data_keys = _mic_data_keys(f)
        _mic_check_layouts(f, data_keys)

        if block_num < 1 || block_num > length(data_keys)
            throw(ArgumentError("Block $block_num out of range (1:$(length(data_keys)))"))
        end

        dk = data_keys[block_num]
        data_path = _resolve_data_path(f, dk)
        dset = f[data_path]
        ndims(dset) in (2, 3) || throw(
            ArgumentError("data block \"$dk\" (block $block_num) is a $(ndims(dset))-D dataset, " *
                "not images")
        )
        Float32.(_read_yx(f, dset))
    end
end

"""
    load_mic_h5(filepath; max_frames=nothing, max_blocks=nothing, frame_range=nothing) -> images, dataset_indices

Load a MIC H5 file. Each block becomes a "dataset".
`max_blocks` keeps the first blocks and `max_frames` the first frames; `frame_range` selects
acquisition frames within those limits, and only the overlapping portions of data blocks are
read. A `max_frames` below 0 or `max_blocks` below 1 is an `ArgumentError`.

Images follow the lab image layout (decision 0040, SMLMDocs `pixels.md`
<https://JuliaSMLM.github.io/SMLMDocs.jl/dev/pixels/>): `[y, x]` then frame. Each
dataset's stored layout is its `dimension_order` attribute (`"y,x,frame"`, `"y,x"`,
`"y,x,z"`, `"HWN"`, `"HW"` load as stored; `"x,y,frame"`, `"x,y"`, `"x,y,z"` are
converted; any other value throws `ArgumentError`, for any block of the file). Untagged
datasets follow the file's writer: Metadata `Writer` starting `"MicroscopeSeqSR"` is
`[y, x]`; otherwise (no `Writer`, or another one) the file is legacy MATLAB `[x, y]` and
data and calibration maps are converted once, at load. An untagged calibration map takes the
layout of the first data block that resolves to a 2-D or 3-D dataset (its tag, or the file's
writer rule),
which can differ from the writer rule when that block is tagged.

The layout rule works by absence: a file without tags whose `Writer` does not start with
`"MicroscopeSeqSR"` is taken as stored `[x, y]`, so a future untagged `[y, x]` writer would
be transposed (square images would hide it); such a writer must tag its datasets. Only the
first channel and z position (`Channel01/Zposition001`) is read; other channels and z
positions are ignored without a warning. A data block that cannot be resolved to a dataset,
or whose dimensions cannot be read, or that is neither a 2-D nor a 3-D dataset, is skipped with a
warning (a failure while reading its pixels is an error), so `dataset_indices` number the readable blocks only: after a skipped
block they differ from the block numbers of [`load_mic_h5_block`](@ref) (with a skipped second
block, the frames of the third block have the value 2 in `dataset_indices` and are block 3 for
`load_mic_h5_block`). A
block stored as a 2-D dataset (one frame) is read as one frame here, although
[`load_mic_h5_info`](@ref) skips it, so its `n_frames` and `frames_per_block` do not count it:
do not index `dataset_indices` with them. If no selected block can be read (`max_blocks = 1`
and an unreadable first block, say), or the file has none, the call throws an `ArgumentError`;
a `frame_range` past the last frame is an error, and so is a file without
`Channel01/Zposition001` (a SMART file; see [`detect_h5_format`](@ref)). Without `frame_range`,
`max_frames` or `max_blocks`, everything is read as `Float32`, four bytes per pixel in
memory: read a long acquisition by `frame_range` or block by block. Pixel size is not read.
See [MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).

Returns:
- images: 3D array (ny × nx × n_frames), `[y, x]`
- dataset_indices: Vector{Int} mapping each frame to its block, as the ordinal of the block
  among the readable ones (1-indexed)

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
        data_keys = _mic_data_keys(f)

        # Validate every block's layout tag before any block is dropped
        _mic_check_layouts(f, data_keys)

        # Limit blocks if requested
        if max_blocks !== nothing
            data_keys = data_keys[1:min(max_blocks, length(data_keys))]
        end

        # Count total frames (using resolved paths)
        frames_per_block = Int[]
        valid_keys = String[]
        for dk in data_keys
            try
                data_path = _resolve_data_path(f, dk)
                dset = f[data_path]
                # a 2-D block is one frame; any other rank is no image stack
                ndims(dset) in (2, 3) || throw(
                    ArgumentError("data block \"$dk\" is a $(ndims(dset))-D dataset, not images")
                )
                push!(frames_per_block, size(dset, 3))
                push!(valid_keys, dk)
            catch e
                e isa InterruptException && rethrow()
                # Skip blocks without valid data, but surface the loss — a silently
                # dropped block otherwise shows up only as a frame-count mismatch.
                @warn "load_mic_h5: skipping unreadable data block \"$dk\"" exception = e
                continue
            end
        end
        isempty(valid_keys) && throw(
            ArgumentError(
                "load_mic_h5: no selected data block of \"$filepath\" could be read " *
                    "($(length(data_keys)) selected)"
            )
        )
        data_keys = valid_keys
        n_frames_total = sum(frames_per_block)
        # Limit frames if requested
        n_to_load = max_frames === nothing ? n_frames_total : min(max_frames, n_frames_total)
        frames = frame_range === nothing ? (1:n_to_load) : frame_range
        checkbounds(Base.OneTo(n_to_load), frames)

        # Get image size from first block
        first_data_path = _resolve_data_path(f, data_keys[1])
        first_data = f[first_data_path]
        yx = _h5_layout(first_data, _mic_default_layout(f)) == :yx
        h, w = yx ? size(first_data)[1:2] : size(first_data)[[2, 1]]

        # Pre-allocate output
        images = Array{Float32}(undef, h, w, length(frames))
        dataset_indices = Vector{Int}(undef, length(frames))

        # Load data blocks
        block_start = 1
        for (block_num, dk) in enumerate(data_keys)
            (isempty(frames) || block_start > last(frames)) && break
            block_end = block_start + frames_per_block[block_num] - 1
            lo, hi = max(first(frames), block_start), min(last(frames), block_end)
            if lo <= hi
                data_path = _resolve_data_path(f, dk)
                local_frames = (lo - block_start + 1):(hi - block_start + 1)
                block_data = _read_yx(f, f[data_path]; frame_range = local_frames)
                dest = (lo - first(frames) + 1):(hi - first(frames) + 1)
                images[:, :, dest] = Float32.(block_data)
                dataset_indices[dest] .= block_num
            end
            block_start = block_end + 1
        end

        return images, dataset_indices
    end
end
