# Raw camera files in HDF5: what the MIC and SMART readers share. The format page is
# docs/src/guide/h5.md.
#
# Image layout (lab decision 0040, SMLMDocs pixels.md): every reader returns images as
# [y, x] then frame and camera maps as (ny, nx). A dataset's stored layout is its
# `dimension_order` attribute; a dataset without one takes the layout rule of its file format.

# Whether a (possibly nested) path exists in an HDF5 file, walked group by group: a name that
# is missing, or that is a dataset where a group is needed (a dataset named `Main`, say), makes
# the path absent, never an error. Anything that cannot be opened along the way also counts as
# absent, but a real interrupt must still propagate. The final name is opened, so a link to
# nothing is absent, unless `link = true`: then only the final link in its parent group must
# exist, as `haskey` says, and a dangling link counts (the format check, as in SMLMAnalysis).
function _h5_exists(f, path; link = false)
    obj = f
    try
        parts = String.(split(path, '/'; keepempty = false))   # HDF5.jl 0.16 wants a String
        for (i, part) in enumerate(parts)
            obj isa Union{HDF5.File, Group} || return false
            haskey(obj, part) || return false
            link && i == length(parts) && return true
            child = obj[part]
            obj === f || close(obj)
            obj = child
        end
        return true
    catch e
        e isa InterruptException && rethrow()
        return false
    finally
        obj === f || close(obj)
    end
end

# Stored layout of an image dataset from its `dimension_order` attribute, exact spellings
# only: `:yx` for "y,x,frame", "y,x", "y,x,z", "HWN", "HW"; `:xy` for "x,y,frame", "x,y",
# "x,y,z". With no attribute, `default` (the legacy rule of the caller's file format)
# applies.
function _h5_layout(obj, default::Symbol)
    a = attrs(obj)
    haskey(a, "dimension_order") || return default
    tag = string(a["dimension_order"])
    tag in ("y,x,frame", "y,x", "y,x,z", "HWN", "HW") && return :yx
    tag in ("x,y,frame", "x,y", "x,y,z") && return :xy
    throw(ArgumentError("unrecognized dimension_order \"$tag\" on $(HDF5.name(obj))"))
end

# Legacy [x, y(, frame)] -> [y, x(, frame)]; the one place an image array is permuted.
_to_yx(a::AbstractArray) = ndims(a) == 2 ? permutedims(a) : permutedims(a, (2, 1, 3))

"""
    detect_h5_format(path) -> Symbol

Tell which raw camera format an HDF5 file holds, from its structure alone: `:smart` for a
SMART microscope file (it has `Main/data`, read by [`load_smart_h5`](@ref)) and `:mic` for a
MIC file (it has `Channel01/Zposition001`, read by [`load_mic_h5`](@ref)). A file with both is
`:smart`. Throws an `ArgumentError` naming the file when it has neither, as a SMART
cell-finding snapshot or an SMLD file does. The structure is looked up group by group, so a
file where `Main` or `Channel01` is a dataset, not a group, is an `ArgumentError` too (or `:mic`
or `:smart` by its other path). A link to nothing at `Main/data` or `Channel01/Zposition001`
counts as the name being there. See
[MIC and SMART files](https://JuliaSMLM.github.io/SMLMio.jl/stable/guide/h5/).

# Example
```julia
using SMLMio

format = detect_h5_format("path/to/data.h5")   # :mic or :smart
images = format === :mic ? load_mic_h5("path/to/data.h5"; max_blocks = 1)[1] :
    load_smart_h5("path/to/data.h5"; frame_range = 1:100)
```
"""
function detect_h5_format(path::AbstractString)
    return h5open(path, "r") do f
        if _h5_exists(f, "Main/data"; link = true)
            return :smart
        elseif _h5_exists(f, "Channel01/Zposition001"; link = true)
            return :mic
        else
            throw(
                ArgumentError(
                    "Unknown H5 format: $path (it has neither Main/data, a SMART file, " *
                        "nor Channel01/Zposition001, a MIC file)"
                )
            )
        end
    end
end
