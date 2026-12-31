using SMLMio, Test
using HDF5: HDF5
using SMLMCore: SCMOSCamera

# ============================================================
# MIC and SMART readers, on simulated files written here in a temporary folder. Image layout
# (lab decision 0040): readers return [y, x] then frame, maps (ny, nx).
# The tests of layout use non-square arrays (ny = 5, nx = 7) with per-pixel content 100y + x,
# so a swapped axis shows up in the shape and in the values.
# ============================================================

const _LAYOUT_NY, _LAYOUT_NX = 5, 7
function _layout_yx(nf = 3)
    return Float32[100y + x + 1000f for y in 1:_LAYOUT_NY, x in 1:_LAYOUT_NX, f in 1:nf]
end
_layout_xy(a) = permutedims(a, (2, 1, 3))   # what a legacy [x, y] writer stores

function _write_smart(path, data; tag = nothing)
    return HDF5.h5open(path, "w") do f
        g = HDF5.create_group(f, "Main")
        g["data"] = UInt16.(data)
        tag === nothing || (HDF5.attrs(g["data"])["dimension_order"] = tag)
    end
end

# blocks: vector of [y, x, frame] arrays; maps: (ny, nx) calibration maps or nothing.
# stored_xy: store the data transposed (a legacy MATLAB file); maps_xy: same for the maps
# (default: like the data). tag / map_tag: dimension_order of the data / of each map.
# flat: each block is a dataset DataNNNN, not a group DataNNNN holding a dataset DataNNNN.
function _write_mic(
        path, blocks; maps = nothing, stored_xy = false, maps_xy = stored_xy,
        writer = nothing, tag = nothing, map_tag = nothing, flat = false
    )
    H5 = HDF5
    st(a, xy) = xy ? (ndims(a) == 2 ? permutedims(a) : _layout_xy(a)) : a
    return H5.h5open(path, "w") do f
        md = H5.create_group(f, "Metadata")
        H5.attrs(md)["Version"] = "SEQv2"
        writer === nothing || (H5.attrs(md)["Writer"] = writer)
        flat && H5.create_group(f, "Channel01/Zposition001")
        for (i, b) in enumerate(blocks)
            dk = "Data" * lpad(i, 4, '0')
            g = flat ? f["Channel01/Zposition001"] :
                H5.create_group(f, "Channel01/Zposition001/$dk")
            g[dk] = round.(UInt16, st(b, stored_xy))
            btag = tag isa AbstractVector ? tag[i] : tag
            btag === nothing || (H5.attrs(g[dk])["dimension_order"] = btag)
        end
        if maps !== nothing
            cg = H5.create_group(f, "Calibration")
            for (k, m) in (
                    ("CCDOffset", maps.offset), ("CCDVar", maps.variance),
                    ("Gain", maps.gain),
                )
                cg[k] = st(m, maps_xy)
                map_tag === nothing || (H5.attrs(cg[k])["dimension_order"] = map_tag)
            end
        end
    end
end

function _layout_maps()
    return (
        offset = Float32[100y + x for y in 1:_LAYOUT_NY, x in 1:_LAYOUT_NX],
        variance = fill(4.0f0, _LAYOUT_NY, _LAYOUT_NX),
        gain = fill(2.0f0, _LAYOUT_NY, _LAYOUT_NX),
    )
end

@testset "SMART legacy untagged [x, y] file loads as [y, x]" begin
    mktempdir() do dir
        path = joinpath(dir, "legacy.h5")
        yx = _layout_yx()
        _write_smart(path, _layout_xy(yx))             # stored (7, 5, 3), untagged
        @test HDF5.h5open(f -> size(f["Main/data"]), path) == (7, 5, 3)
        @test load_smart_h5(path) == UInt16.(yx)
        @test size(load_smart_h5(path)) == (5, 7, 3)
        data, info = smart_h5_to_array(path)
        @test data == UInt16.(yx)
        @test (info.height, info.width, info.nframes) == (5, 7, 3)
        @test load_smart_h5_info(path).height == 5
        @test load_smart_h5_info(path).width == 7
        @test load_smart_h5(path; frame_range = 2) == UInt16.(yx[:, :, 2])
        @test load_smart_h5(path; frame_range = 2:3) == UInt16.(yx[:, :, 2:3])
        @test smart_h5_to_array(path; max_frames = 2)[1] == UInt16.(yx[:, :, 1:2])
    end
end

@testset "SMART tagged files load as stored" begin
    mktempdir() do dir
        yx = _layout_yx()
        for tag in ("HWN", "y,x,frame")
            path = joinpath(dir, "tagged.h5")
            _write_smart(path, yx; tag = tag)         # stored (5, 7, 3)
            @test load_smart_h5(path) == UInt16.(yx)
            @test smart_h5_to_array(path)[1] == UInt16.(yx)
            info = load_smart_h5_info(path)
            @test (info.height, info.width, info.nframes) == (5, 7, 3)
            @test load_smart_h5(path; frame_range = 3) == UInt16.(yx[:, :, 3])
        end
    end
end

@testset "MIC legacy MATLAB [x, y] file loads as [y, x]" begin
    mktempdir() do dir
        path = joinpath(dir, "matlab.h5")
        b1, b2 = _layout_yx(3), _layout_yx(2) .+ 5000.0f0
        maps = _layout_maps()
        _write_mic(path, [b1, b2]; maps = maps, stored_xy = true)   # no Writer
        other = joinpath(dir, "other.h5")   # a Writer that is not MicroscopeSeqSR: legacy
        _write_mic(
            other, [b1, b2]; maps = maps, stored_xy = true, writer = "SomeOtherWriter 1.0"
        )
        @test load_mic_h5(other)[1] == load_mic_h5(path)[1]
        @test load_mic_h5_calibration(other).offset == maps.offset
        @test load_mic_h5_block(path, 1) == b1
        @test load_mic_h5_block(path, 2) == b2
        images, idx = load_mic_h5(path)
        @test size(images) == (5, 7, 5)
        @test images == cat(b1, b2; dims = 3)
        @test idx == [1, 1, 1, 2, 2]
        @test load_mic_h5(path; max_frames = 4)[1] == images[:, :, 1:4]
        info = load_mic_h5_info(path)
        @test (info.height, info.width, info.n_frames) == (5, 7, 5)
        cal = load_mic_h5_calibration(path)
        @test size(cal.offset) == (5, 7)
        @test cal.offset == maps.offset
        cam = build_camera_from_mic_h5(path; pixel_size = 0.1)
        @test size(cam.offset) == (5, 7)
        @test (length(cam.pixel_edges_x), length(cam.pixel_edges_y)) == (8, 6)
        # the map pixel [y, x] belongs to the data pixel [y, x] it was written with
        @test cam.offset[4, 6] == 100 * 4 + 6
        @test cam.offset[2, 7] == 100 * 2 + 7
    end
end

@testset "MIC from the SEQv2 writer and tagged MIC load as stored" begin
    mktempdir() do dir
        b = _layout_yx(3)
        maps = _layout_maps()
        cases = (
            (writer = "MicroscopeSeqSR 0.1.0-DEV", tag = nothing),
            (writer = nothing, tag = "y,x,frame"),
        )
        for c in cases
            path = joinpath(dir, "julia.h5")
            _write_mic(path, [b]; maps = maps, writer = c.writer, tag = c.tag)
            @test load_mic_h5_block(path, 1) == b
            @test load_mic_h5(path)[1] == b
            info = load_mic_h5_info(path)
            @test (info.height, info.width) == (5, 7)
            @test load_mic_h5_calibration(path).offset == maps.offset
            cam = build_camera_from_mic_h5(path; pixel_size = 0.1)
            @test size(cam.offset) == (5, 7)
            @test cam.offset[4, 6] == 406
        end
    end
end

@testset "MIC missing camera calibration gives actionable errors" begin
    mktempdir() do dir
        for stored_xy in (false, true)
            path = joinpath(dir, "uncalibrated.h5")
            tag = stored_xy ? nothing : "y,x,frame"
            _write_mic(path, [_layout_yx()]; stored_xy = stored_xy, tag = tag)
            @test !load_mic_h5_info(path).has_calibration
            for build in (
                    () -> build_camera_from_mic_h5(path; pixel_size = 0.1),
                    () -> load_mic_h5_calibration(path),
                    () -> load_mic_h5_calibration_for_scmos(path),
                )
                err = try
                    build()
                catch e
                    e
                end
                @test err isa ArgumentError
                msg = sprint(showerror, err)
                @test occursin(path, msg)
                @test occursin("no camera calibration", msg)
                for entry in ("Calibration/CCDOffset", "Calibration/CCDVar", "Calibration/Gain")
                    @test occursin(entry, msg)
                end
                @test occursin("IdealCamera(1:7, 1:5, pixel_size)", msg)
                @test occursin("pass it as camera", msg)
            end
        end

        # An existing group can still lack any one of the required maps.
        for entry in ("Calibration/CCDOffset", "Calibration/CCDVar", "Calibration/Gain")
            path = joinpath(dir, "incomplete.h5")
            _write_mic(path, [_layout_yx()]; maps = _layout_maps(), tag = "y,x,frame")
            HDF5.h5open(path, "r+") do f
                HDF5.delete_object(f, entry)
            end
            @test !load_mic_h5_info(path).has_calibration
            err = try
                build_camera_from_mic_h5(path; pixel_size = 0.1)
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("missing entries: $entry.", sprint(showerror, err))
        end

        path = joinpath(dir, "calibrated.h5")
        maps = _layout_maps()
        _write_mic(path, [_layout_yx()]; maps = maps, tag = "y,x,frame")
        @test load_mic_h5_info(path).has_calibration
        cam = build_camera_from_mic_h5(path; pixel_size = 0.1, qe = 0.8)
        @test cam isa SCMOSCamera
        @test cam.offset == maps.offset
        @test cam.readnoise == sqrt.(maps.variance) ./ maps.gain
        @test cam.gain == 1.0f0 ./ maps.gain
        @test cam.qe == 0.8f0
        @test cam.pixel_edges_x ≈ (0:7) .* 0.1f0
        @test cam.pixel_edges_y ≈ (0:5) .* 0.1f0
    end
end

@testset "MIC two-dimensional blocks load as a single frame" begin
    mktempdir() do dir
        frame = _layout_yx(1)[:, :, 1]
        for kw in ((tag = "y,x",), (stored_xy = true,), (stored_xy = true, tag = "x,y"))
            path = joinpath(dir, "single_frame.h5")
            _write_mic(path, [frame]; kw...)
            expected = reshape(frame, _LAYOUT_NY, _LAYOUT_NX, 1)
            for selection in ((;), (frame_range = 1:1,), (max_frames = 1,))
                images, indices = load_mic_h5(path; selection...)
                @test images == expected
                @test size(images) == (_LAYOUT_NY, _LAYOUT_NX, 1)
                @test indices == [1]
            end

            # A range may start in the matrix block and continue into a 3-D block.
            following = _layout_yx(2) .+ 5000.0f0
            _write_mic(path, [frame, following]; kw...)
            images, indices = load_mic_h5(path; frame_range = 1:2)
            @test images == cat(expected, following[:, :, 1:1]; dims = 3)
            @test indices == [1, 2]
        end
    end
end

@testset "MIC acquisition frame ranges read across blocks in [y, x] layout" begin
    mktempdir() do dir
        blocks = [_layout_yx(4), _layout_yx(3) .+ 5000.0f0, _layout_yx(2) .+ 10_000.0f0]
        for kw in (
                (stored_xy = true,),
                (writer = "MicroscopeSeqSR 0.1.0-DEV",),
                (tag = "y,x,frame",),
                (stored_xy = true, tag = "x,y,frame"),
            )
            path = joinpath(dir, "ranges.h5")
            _write_mic(path, blocks; kw...)
            full, full_indices = load_mic_h5(path)
            # Within a block, crossing a boundary, exact block end, acquisition end,
            # one frame, all blocks, and an empty selection.
            for frames in (2:3, 3:6, 2:4, 8:9, 9:9, 1:9, 4:3)
                actual, indices = load_mic_h5(path; frame_range = frames)
                @test actual == full[:, :, frames]
                @test size(actual) == (_LAYOUT_NY, _LAYOUT_NX, length(frames))
                @test eltype(actual) === Float32
                @test indices == full_indices[frames]
            end
            @test_throws BoundsError load_mic_h5(path; frame_range = 0:2)
            @test_throws BoundsError load_mic_h5(path; frame_range = 8:10)
        end

        # Each block's tag wins even when adjacent blocks have different stored layouts.
        path = joinpath(dir, "mixed.h5")
        _write_mic(path, blocks; tag = "y,x,frame")
        HDF5.h5open(path, "r+") do f
            g = f["Channel01/Zposition001/Data0002"]
            HDF5.delete_object(g, "Data0002")
            g["Data0002"] = round.(UInt16, _layout_xy(blocks[2]))
            HDF5.attrs(g["Data0002"])["dimension_order"] = "x,y,frame"
        end
        full, full_indices = load_mic_h5(path)
        @test full == cat(blocks...; dims = 3)
        actual, indices = load_mic_h5(path; frame_range = 3:8)
        @test actual == full[:, :, 3:8]
        @test indices == full_indices[3:8]
    end
end

@testset "unknown dimension_order throws ArgumentError" begin
    mktempdir() do dir
        smart = joinpath(dir, "s.h5")
        _write_smart(smart, _layout_yx(); tag = "XYN (dim1 = SLM x)")
        @test_throws ArgumentError load_smart_h5(smart)
        @test_throws ArgumentError load_smart_h5_info(smart)
        @test_throws ArgumentError smart_h5_to_array(smart)
        err = try
            load_smart_h5(smart)
        catch e
            e
        end
        @test occursin("XYN (dim1 = SLM x)", sprint(showerror, err))
        mic = joinpath(dir, "m.h5")
        _write_mic(mic, [_layout_yx()]; tag = "frame,y,x")
        @test_throws ArgumentError load_mic_h5(mic)
        @test_throws ArgumentError load_mic_h5_block(mic, 1)
    end
end

@testset "exact dimension_order spellings only" begin
    mktempdir() do dir
        yx, bad = _layout_yx(), ["x,yframe", "x,y,garbage", "x,y,z,frame", "y,x,", "hwn"]
        for tag in bad
            smart = joinpath(dir, "s.h5")
            _write_smart(smart, yx; tag = tag)
            @test_throws ArgumentError load_smart_h5(smart)
            @test_throws ArgumentError smart_h5_to_array(smart)
            mic = joinpath(dir, "m.h5")
            _write_mic(mic, [yx]; tag = tag)
            @test_throws ArgumentError load_mic_h5(mic)
        end
        for tag in ("x,y,frame", "x,y,z")   # exact [x, y] spellings convert
            smart = joinpath(dir, "sx.h5")
            _write_smart(smart, _layout_xy(yx); tag = tag)
            @test load_smart_h5(smart) == UInt16.(yx)
            mic = joinpath(dir, "mx.h5")
            _write_mic(mic, [yx]; stored_xy = true, tag = tag)
            @test load_mic_h5(mic)[1] == yx
        end
        for tag in ("y,x", "y,x,z", "HW")   # exact [y, x] spellings load as stored
            smart = joinpath(dir, "sy.h5")
            _write_smart(smart, yx; tag = tag)
            @test load_smart_h5(smart) == UInt16.(yx)
        end
    end
end

@testset "unknown tag in any MIC block throws, never a zero-size info" begin
    mktempdir() do dir
        b = _layout_yx()
        for tags in (["frame,y,x", "y,x,frame"], ["y,x,frame", "frame,y,x"])
            path = joinpath(dir, "blocks.h5")
            _write_mic(path, [b, b]; tag = tags)
            @test_throws ArgumentError load_mic_h5_info(path)
            @test_throws ArgumentError load_mic_h5(path)
            @test_throws ArgumentError load_mic_h5_block(path, 1)
            @test_throws ArgumentError load_mic_h5_block(path, 2)
        end
    end
end

@testset "MIC maps follow the data layout, own tag wins, mismatch throws" begin
    mktempdir() do dir
        b, maps = _layout_yx(), _layout_maps()
        # tagged [y, x] data, untagged maps, no Writer: maps take the data's layout
        p1 = joinpath(dir, "tagged_data.h5")
        _write_mic(p1, [b]; maps = maps, tag = "y,x,frame")
        @test load_mic_h5(p1)[1] == b
        @test load_mic_h5_calibration(p1).offset == maps.offset
        @test size(build_camera_from_mic_h5(p1; pixel_size = 0.1).offset) == (5, 7)
        # tagged [y, x] maps with untagged legacy [x, y] data
        p2 = joinpath(dir, "tagged_maps.h5")
        _write_mic(p2, [b]; maps = maps, stored_xy = true, maps_xy = false, map_tag = "y,x")
        @test load_mic_h5(p2)[1] == b
        @test load_mic_h5_calibration(p2).offset == maps.offset
        # untagged maps in a Writer file follow the Writer rule too
        p3 = joinpath(dir, "writer.h5")
        _write_mic(p3, [b]; maps = maps, writer = "MicroscopeSeqSR 0.1.0-DEV")
        @test load_mic_h5_calibration(p3).offset == maps.offset
        # legacy data with maps whose size does not match: ArgumentError naming both
        p4 = joinpath(dir, "mismatch.h5")
        bad = (
            offset = fill(1.0f0, 6, 7), variance = fill(1.0f0, 6, 7),
            gain = fill(1.0f0, 6, 7),
        )
        _write_mic(
            p4, [b]; maps = bad, stored_xy = true, maps_xy = false, map_tag = "y,x"
        )
        err = try
            load_mic_h5_calibration(p4)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("(6, 7)", err.msg) && occursin("(5, 7)", err.msg)
        @test_throws ArgumentError build_camera_from_mic_h5(p4; pixel_size = 0.1)
    end
end

@testset "max_blocks does not skip the layout check of later blocks" begin
    mktempdir() do dir
        b = _layout_yx()
        path = joinpath(dir, "later.h5")
        _write_mic(path, [b, b]; tag = ["y,x,frame", "frame,y,x"])
        @test_throws ArgumentError load_mic_h5(path; max_blocks = 1)
        @test_throws ArgumentError load_mic_h5(path)
    end
end

@testset "calibration readers check the layout tag of every block" begin
    mktempdir() do dir
        b, maps = _layout_yx(), _layout_maps()
        path = joinpath(dir, "cal_later.h5")
        _write_mic(path, [b, b]; maps = maps, tag = ["y,x,frame", "frame,y,x"])
        @test_throws ArgumentError load_mic_h5_calibration(path)
        @test_throws ArgumentError load_mic_h5_calibration_for_scmos(path)
        @test_throws ArgumentError build_camera_from_mic_h5(path; pixel_size = 0.1)
        # a calibration-only file (no data block) still loads, by the Writer rule
        only = joinpath(dir, "cal_only.h5")
        _write_mic(only, Matrix{Float32}[]; maps = maps, stored_xy = true)
        @test load_mic_h5_calibration(only).offset == maps.offset
    end
end

@testset "MIC H5 calibration units" begin
    # SMITE convention: RawData = Gain_stored*photons + Offset (ADU); CCDVar is the
    # dark variance in ADU^2. Regression coverage for the ADU -> e- readnoise conversion
    # (load_mic_h5_calibration_for_scmos must divide by the stored ADU/e- gain, not
    # just take sqrt(variance)).
    mktempdir() do dir
        path = joinpath(dir, "cal.h5")
        offset_adu = fill(100.0, 4, 4)
        gain_stored = fill(2.0, 4, 4)  # ADU/e-
        var_adu2 = fill(4.0, 4, 4)     # ADU^2 -> readnoise = sqrt(4)/2 = 1.0 e- rms
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Calibration")
            g["CCDOffset"] = offset_adu
            g["CCDVar"] = var_adu2
            g["Gain"] = gain_stored
        end

        cal = load_mic_h5_calibration_for_scmos(path)
        @test all(cal.readnoise .≈ 1.0f0)
        @test all(cal.gain .≈ 0.5f0)     # e-/ADU = 1/gain_stored
        @test all(cal.offset .≈ 100.0f0)

        cam = build_camera_from_mic_h5(path; pixel_size = 0.1)
        @test all(cam.readnoise .≈ 1.0f0)
        @test all(cam.gain .≈ 0.5f0)
        @test all(cam.offset .≈ 100.0f0)
    end
end

@testset "load_mic_h5 warns on an unreadable data block" begin
    # Data002 is a group without its nested dataset, so _resolve_data_path
    # throws for it; load_mic_h5 and load_mic_h5_info must @warn (naming the block and the
    # error) and skip it, load_mic_h5_block must throw.
    mktempdir() do dir
        path = joinpath(dir, "corrupt.h5")
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            g["Data001"] = rand(Float32, 4, 4, 3)
            HDF5.create_group(g, "Data002")
        end
        images, dataset_indices = @test_logs (
            :warn, r"load_mic_h5: skipping unreadable data block \"Data002\""
        ) match_mode = :any load_mic_h5(path)
        @test size(images, 3) == 3
        @test all(==(1), dataset_indices)

        info = @test_logs (
            :warn, r"load_mic_h5_info: skipping unreadable data block \"Data002\""
        ) match_mode = :any load_mic_h5_info(path)
        @test info.n_blocks == 2              # the raw key count: ordinals stay aligned
        @test info.frames_per_block == [3]
        @test info.n_frames == 3
        @test load_mic_h5_block(path, 1) isa Array{Float32, 3}
        @test_throws Exception load_mic_h5_block(path, 2)       # the unreadable block
        @test_throws ArgumentError load_mic_h5_block(path, 3)   # out of range
    end
end

@testset "load_smart_h5 with an integer frame_range returns one frame" begin
    # `data[:, :, frame_range]` returns a Matrix (not a 3-D array) for an Int
    # frame_range -- a single frame index, not just a range, is a supported
    # (and documented) call shape.
    mktempdir() do dir
        path = joinpath(dir, "smart.h5")
        data = rand(UInt16, 8, 6, 3)
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Main")
            g["data"] = data
            # tagged [y, x]: an untagged file would be legacy [x, y] and convert
            HDF5.attrs(g["data"])["dimension_order"] = "HWN"
        end

        frame = load_smart_h5(path; frame_range = 2)
        @test frame isa Matrix
        @test frame == data[:, :, 2]

        frames = load_smart_h5(path; frame_range = 2:3)
        @test size(frames) == (8, 6, 2)
    end
end

@testset "build_camera_from_mic_h5 with one gain for all pixels" begin
    mktempdir() do dir
        path = joinpath(dir, "gain.h5")
        function write_maps(gain; variance = fill(4.0, size(gain)))
            offset = [100.0y + x for y in axes(gain, 1), x in axes(gain, 2)]
            block = zeros(Float32, size(gain)..., 2)
            _write_mic(path, [block]; maps = (; offset, variance, gain), stored_xy = true)
            return offset
        end
        camera(; kw...) = build_camera_from_mic_h5(path; pixel_size = 0.1, kw...)

        # The gain is 1 / 2.1: the mean of 1.5, 2.0, 2.5 and 2.4. The pixel with 10 is left out of
        # it and marked dead, with the map's read noise; the one with 0 stays as the map has it.
        # (SMLMAnalysis tests the same numbers.)
        stored = [1.5 2.0 2.5; 2.4 10.0 0.0]
        offset = write_maps(stored)
        uniform = camera(; gain = :uniform)
        @test uniform.gain ≈ Float32[1 / 2.1 1 / 2.1 1 / 2.1; 1 / 2.1 0 Inf]
        @test uniform.readnoise ≈ Float32[2 / 2.1 2 / 2.1 2 / 2.1; 2 / 2.1 2 / 10 Inf]
        @test uniform.offset == offset
        @test uniform isa SCMOSCamera{Float32}
        @test camera(; gain = :uniform, qe = 0.8).qe == 0.8f0

        # Both limits of the mean: 0.9 and 4.6 are more than a factor of 2 from the live median, 2.0,
        # and the dead pixels do not count in that median.
        write_maps([2.0 2.0 2.4; 0.9 4.6 0.0; 0.0 0.0 0.0])
        uniform = camera(; gain = :uniform)
        @test uniform.gain ≈ Float32[3 / 6.4 3 / 6.4 3 / 6.4; 0 0 Inf; Inf Inf Inf]
        @test uniform.readnoise[2, 1:2] ≈ Float32[2 / 0.9, 2 / 4.6]

        # the default is the map
        write_maps(stored)
        for cam in (camera(), camera(; gain = :map))
            @test cam.gain == Float32.(1 ./ stored)
            @test cam.readnoise == Float32.(2 ./ stored)
            @test cam.offset == offset
        end

        # read noise stays a map; negative and not finite gains are dead and keep their values
        write_maps([2.0 NaN 2.0; -1.0 2.0 Inf]; variance = [4.0 4.0 16.0; 4.0 36.0 4.0])
        uniform, default = camera(; gain = :uniform), camera()
        @test uniform.readnoise[[1, 4, 5]] == [1, 3, 2]      # sqrt(4), sqrt(36), sqrt(16) over 2
        @test isequal(uniform.gain, default.gain) && isequal(uniform.readnoise, default.readnoise)

        write_maps([0.0 NaN; -1.0 Inf])
        err = @test_throws ArgumentError camera(; gain = :uniform)
        @test occursin("no finite gain above 0", err.value.msg)

        for wrong in (0.46, :mean, "map", nothing)     # refused before the file is opened
            err = @test_throws ArgumentError build_camera_from_mic_h5(
                joinpath(dir, "none.h5"); pixel_size = 0.1, gain = wrong
            )
            @test occursin("gain must be :map", err.value.msg) && occursin(repr(wrong), err.value.msg)
        end
    end
end

# The two fixes made in the move, from SMLMAnalysis's main branch after 0.2.0 (where the
# readers were last changed): each of these fails on that code.

@testset "has_calibration is true only with CCDOffset, CCDVar and Gain" begin
    mktempdir() do dir
        path = joinpath(dir, "cal.h5")
        _write_mic(path, [_layout_yx()]; tag = "y,x,frame")
        @test !load_mic_h5_info(path).has_calibration                 # no group
        HDF5.h5open(f -> HDF5.create_group(f, "Calibration"), path, "r+")
        @test !load_mic_h5_info(path).has_calibration                 # an empty group
        HDF5.h5open(path, "r+") do f
            f["Calibration/CCDOffset"] = fill(1.0f0, 5, 7)
            f["Calibration/CCDVar"] = fill(1.0f0, 5, 7)
        end
        @test !load_mic_h5_info(path).has_calibration                 # two of the three
        HDF5.h5open(path, "r+") do f
            f["Calibration/Gain"] = fill(1.0f0, 5, 7)
        end
        @test load_mic_h5_info(path).has_calibration                  # all three
        @test build_camera_from_mic_h5(path; pixel_size = 0.1) isa SCMOSCamera
    end
end

@testset "an unknown file or block is an ArgumentError" begin
    mktempdir() do dir
        mic, smart = joinpath(dir, "mic.h5"), joinpath(dir, "smart.h5")
        _write_mic(mic, [_layout_yx()]; tag = "y,x,frame")
        _write_smart(smart, _layout_yx(); tag = "HWN")
        @test detect_h5_format(mic) === :mic
        @test detect_h5_format(smart) === :smart
        @test detect_h5_format(SubString(mic, 1)) === :mic            # any string type

        # a file with both: Main/data wins
        both = joinpath(dir, "both.h5")
        _write_mic(both, [_layout_yx()]; tag = "y,x,frame")
        HDF5.h5open(both, "r+") do f
            f["Main/data"] = UInt16.(_layout_yx())
        end
        @test detect_h5_format(both) === :smart

        # neither: a SMART cell-finding snapshot has Main but no Main/data; an empty file
        for name in ("snapshot.h5", "empty.h5")
            other = joinpath(dir, name)
            HDF5.h5open(other, "w") do f
                name == "snapshot.h5" &&
                    (HDF5.create_group(f, "Main")["image"] = rand(UInt16, 4, 3))
            end
            err = try
                detect_h5_format(other)
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin(other, sprint(showerror, err))
        end

        # a data group without its nested dataset: neither a dataset nor a group of one
        path = joinpath(dir, "hollow.h5")
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            g["Data001"] = rand(Float32, 4, 4, 3)
            HDF5.create_group(g, "Data002")
        end
        err = try
            load_mic_h5_block(path, 2)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("Data002", sprint(showerror, err))
    end
end

@testset "readers take any string path" begin
    mktempdir() do dir
        path = joinpath(dir, "mic.h5")
        _write_mic(path, [_layout_yx()]; maps = _layout_maps(), tag = "y,x,frame")
        p = SubString(path, 1)
        @test load_mic_h5(p)[1] == load_mic_h5(path)[1]
        @test load_mic_h5_info(p) == load_mic_h5_info(path)
        @test load_mic_h5_block(p, 1) == load_mic_h5_block(path, 1)
        @test load_mic_h5_calibration(p) == load_mic_h5_calibration(path)
        @test build_camera_from_mic_h5(p; pixel_size = 0.1).offset == _layout_maps().offset
        smart = joinpath(dir, "smart.h5")
        _write_smart(smart, _layout_yx(); tag = "HWN")
        ps = SubString(smart, 1)
        @test load_smart_h5(ps) == load_smart_h5(smart)
        @test load_smart_h5_info(ps) == load_smart_h5_info(smart)
        @test smart_h5_to_array(ps)[1] == load_smart_h5(smart)
    end
end

# The testsets below pin behavior of SMLMAnalysis's main branch (7f5f147) that is kept: flat
# block datasets, dataset_indices after a skipped block, load_mic_h5 and load_mic_h5_block on a
# block stored as a 2-D dataset, and detect_h5_format on links to nothing at Main/data or
# Channel01/Zposition001. Others pin behavior that is new: the limits of load_mic_h5 (negative
# max_frames, max_blocks below 1), detect_h5_format on files where Main or Channel01 is a
# dataset, and (from 0.1.2) load_mic_h5_info counting a 2-D block as one frame, where
# SMLMAnalysis skips it.

@testset "flat MIC datasets (no block group) load like block groups" begin
    mktempdir() do dir
        b1, b2 = _layout_yx(3), _layout_yx(2) .+ 5000.0f0
        for kw in (
                (stored_xy = true,), (tag = "y,x,frame",),
                (writer = "MicroscopeSeqSR 0.1.0-DEV",),
            )
            flat, grouped = joinpath(dir, "flat.h5"), joinpath(dir, "grouped.h5")
            _write_mic(flat, [b1, b2]; flat = true, kw...)
            _write_mic(grouped, [b1, b2]; kw...)
            @test load_mic_h5(flat)[1] == cat(b1, b2; dims = 3)
            @test load_mic_h5(flat) == load_mic_h5(grouped)
            @test load_mic_h5_block(flat, 2) == b2
            @test load_mic_h5_info(flat).frames_per_block == [3, 2]
            @test (load_mic_h5_info(flat).height, load_mic_h5_info(flat).width) == (5, 7)
        end
    end
end

@testset "a negative max_frames or max_blocks is an ArgumentError" begin
    mktempdir() do dir
        path = joinpath(dir, "limits.h5")
        _write_mic(path, [_layout_yx(3), _layout_yx(2)]; tag = "y,x,frame")
        for kw in (
                (max_frames = -1,), (max_blocks = -1,), (max_blocks = 0,),
                (max_frames = -5, frame_range = 1:2),
            )
            err = try
                load_mic_h5(path; kw...)
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin(string(first(keys(kw))), sprint(showerror, err))
        end
        @test size(load_mic_h5(path; max_frames = 0)[1]) == (5, 7, 0)
        @test size(load_mic_h5(path; max_frames = 4)[1], 3) == 4
        @test size(load_mic_h5(path; max_blocks = 1)[1], 3) == 3
    end
end

@testset "dataset_indices number the readable blocks, load_mic_h5_block the stored ones" begin
    mktempdir() do dir
        path = joinpath(dir, "skipped.h5")
        b1, b3 = _layout_yx(2), _layout_yx(3) .+ 5000.0f0
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            for (dk, b) in (("Data0001", b1), ("Data0003", b3))
                g[dk] = round.(UInt16, b)
                HDF5.attrs(g[dk])["dimension_order"] = "y,x,frame"
            end
            HDF5.create_group(g, "Data0002")      # a group without its dataset
        end
        skipped2 = r"skipping unreadable data block \"Data0002\""
        images, indices = @test_logs (:warn, skipped2) match_mode = :any load_mic_h5(path)
        @test images == cat(b1, b3; dims = 3)
        @test indices == [1, 1, 2, 2, 2]          # ordinals among the readable blocks
        info = @test_logs (:warn, skipped2) match_mode = :any load_mic_h5_info(path)
        @test info.n_blocks == 3 && info.frames_per_block == [2, 3]
        @test load_mic_h5_block(path, 3) == b3    # block 3: its frames have the value 2 above
        @test_throws ArgumentError load_mic_h5_block(path, 2)
    end
end

@testset "MIC blocks are read in the order of their numbers" begin
    mktempdir() do dir
        # As text, Data10000 sorts before Data9999 and Data10 before Data2
        for names in (("Data9998", "Data9999", "Data10000"), ("Data1", "Data2", "Data10"))
            path = joinpath(dir, names[1] * ".h5")
            blocks = [_layout_yx(2) .+ 5000.0f0 * i for i in 1:3]
            HDF5.h5open(path, "w") do f
                g = HDF5.create_group(f, "Channel01/Zposition001")
                for i in (3, 1, 2)
                    g[names[i]] = round.(UInt16, blocks[i])
                    HDF5.attrs(g[names[i]])["dimension_order"] = "y,x,frame"
                end
            end
            @test load_mic_h5(path)[1] == cat(blocks...; dims = 3)
            @test [load_mic_h5_block(path, i) for i in 1:3] == blocks
        end
    end
end

@testset "only Data and a number names a MIC data block" begin
    mktempdir() do dir
        path = joinpath(dir, "extra.h5")
        blocks = [_layout_yx(2), _layout_yx(3) .+ 5000.0f0]
        _write_mic(path, blocks; tag = "y,x,frame", maps = _layout_maps())
        extra = ("DataMean", "Data0001_old", "Data")     # a mean image, a copy of a block, no number
        HDF5.h5open(path, "r+") do f
            g = f["Channel01/Zposition001"]
            for (k, a) in zip(extra, (_layout_yx(1)[:, :, 1], _layout_yx(2), _layout_yx(2)))
                g[k] = a
                HDF5.attrs(g[k])["dimension_order"] = ndims(a) == 2 ? "y,x" : "y,x,frame"
            end
        end
        said(who) = (:warn, Regex("^$who: leaving out \"Data\", \"Data0001_old\", \"DataMean\" "))
        images, indices = @test_logs said("load_mic_h5") load_mic_h5(path)
        @test images == cat(blocks...; dims = 3) && indices == [1, 1, 2, 2, 2]
        info = @test_logs said("load_mic_h5_info") load_mic_h5_info(path)
        @test info.n_blocks == 2 && info.frames_per_block == [2, 3] && info.n_frames == 5
        @test [load_mic_h5_block(path, i) for i in 1:2] == blocks
        left = "out of range (1:2), leaving out \"Data\", \"Data0001_old\", \"DataMean\""
        @test_throws left load_mic_h5_block(path, 3)
        # What is no block has no layout to check
        HDF5.h5open(path, "r+") do f
            mean_image = f["Channel01/Zposition001/DataMean"]
            HDF5.delete_attribute(mean_image, "dimension_order")
            HDF5.attrs(mean_image)["dimension_order"] = "no layout"
        end
        @test load_mic_h5_block(path, 1) == blocks[1]
        @test load_mic_h5_calibration(path).offset == _layout_maps().offset
        # A file with no other name says nothing; one with only such names has no block
        HDF5.h5open(f -> foreach(k -> HDF5.delete_object(f, "Channel01/Zposition001/$k"), extra), path, "r+")
        @test (@test_logs load_mic_h5(path))[1] == images
        @test_throws ArgumentError("Block 3 out of range (1:2)") load_mic_h5_block(path, 3)
        HDF5.h5open(path, "w") do f
            HDF5.create_group(f, "Channel01/Zposition001")["DataMean"] = _layout_yx(1)[:, :, 1]
        end
        @test_logs (:warn, r"leaving out \"DataMean\"") @test_throws ArgumentError load_mic_h5(path)
    end
end

@testset "a MIC block stored as a 2-D dataset is one frame to every reader" begin
    mktempdir() do dir
        path = joinpath(dir, "twod.h5")
        frame = _layout_yx(1)[:, :, 1]
        following = _layout_yx(2) .+ 5000.0f0
        _write_mic(path, [frame, following]; tag = ["y,x", "y,x,frame"])
        # load_mic_h5 reads it as one frame ...
        images, indices = load_mic_h5(path)
        @test images == cat(reshape(frame, 5, 7, 1), following; dims = 3)
        @test indices == [1, 2, 2]
        # ... load_mic_h5_block returns the matrix ...
        @test load_mic_h5_block(path, 1) == frame
        @test load_mic_h5_block(path, 1) isa Matrix{Float32}
        # ... and load_mic_h5_info counts it as one frame, without a warning
        info = @test_logs load_mic_h5_info(path)
        @test info.n_blocks == 2 && info.frames_per_block == [1, 2] && info.n_frames == 3
    end
end

@testset "detect_h5_format on files where a name is a dataset, not a group" begin
    mktempdir() do dir
        # a scalar dataset named Main: not a SMART file; MIC when the MIC data are there
        path = joinpath(dir, "main_scalar.h5")
        HDF5.h5open(path, "w") do f
            f["Main"] = 1.0
        end
        err = try
            detect_h5_format(path)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(path, sprint(showerror, err))

        both = joinpath(dir, "main_scalar_mic.h5")
        _write_mic(both, [_layout_yx()]; tag = "y,x,frame")
        HDF5.h5open(f -> (f["Main"] = 1.0), both, "r+")
        @test detect_h5_format(both) === :mic

        # the same for Channel01 and for Main/data
        chan = joinpath(dir, "chan_scalar.h5")
        HDF5.h5open(chan, "w") do f
            f["Channel01"] = 1.0
        end
        @test_throws ArgumentError detect_h5_format(chan)
        smart = joinpath(dir, "smart_chan_scalar.h5")
        _write_smart(smart, _layout_yx(); tag = "y,x,frame")
        HDF5.h5open(f -> (f["Channel01"] = 1.0), smart, "r+")
        @test detect_h5_format(smart) === :smart
        deep = joinpath(dir, "main_data_group.h5")
        HDF5.h5open(f -> (f["Main/data/x"] = 1.0), deep, "w")   # Main/data is a group: a SMART file
        @test detect_h5_format(deep) === :smart

        # a soft link to nothing at the final name counts as the name being there (as in
        # SMLMAnalysis), whether or not the other name is also present
        softlink(f, group, name) = HDF5.API.h5l_create_soft(
            "/nowhere/at/all", HDF5.create_group(f, group), name,
            HDF5.API.H5P_DEFAULT, HDF5.API.H5P_DEFAULT,
        )
        dangling_smart = joinpath(dir, "dangling_smart.h5")
        HDF5.h5open(f -> softlink(f, "Main", "data"), dangling_smart, "w")
        @test detect_h5_format(dangling_smart) === :smart
        both_names = joinpath(dir, "dangling_smart_mic.h5")
        HDF5.h5open(both_names, "w") do f
            softlink(f, "Main", "data")
            HDF5.create_group(f, "Channel01/Zposition001")
        end
        @test detect_h5_format(both_names) === :smart
        dangling_mic = joinpath(dir, "dangling_mic.h5")
        HDF5.h5open(f -> softlink(f, "Channel01", "Zposition001"), dangling_mic, "w")
        @test detect_h5_format(dangling_mic) === :mic
    end
end

# Review round 1 of release 0.1.1: each of these fails on the release commit da6861f.

@testset "calibration maps must be 2-D, with or without a data block" begin
    mktempdir() do dir
        maps3 = (
            offset = fill(1.0f0, 5, 7, 2), variance = fill(1.0f0, 5, 7, 2),
            gain = fill(1.0f0, 5, 7, 2),
        )
        # a calibration-only file (no data block): three same-shaped rank-3 arrays passed
        nodata = joinpath(dir, "nodata3d.h5")
        _write_mic(nodata, Matrix{Float32}[]; maps = maps3)
        # a file with data: the maps do not match the data's (ny, nx)
        withdata = joinpath(dir, "data3d.h5")
        _write_mic(withdata, [_layout_yx()]; maps = maps3, tag = "y,x,frame")
        for path in (nodata, withdata)
            for call in (
                    () -> load_mic_h5_calibration(path),
                    () -> load_mic_h5_calibration_for_scmos(path),
                    () -> build_camera_from_mic_h5(path; pixel_size = 0.1),
                )
                err = try
                    call()
                catch e
                    e
                end
                @test err isa ArgumentError
                @test occursin("Calibration/CCDOffset", err.msg) && occursin("2-D", err.msg)
            end
        end
        # a legacy [x, y] calibration-only file with rank-3 maps too
        legacy = joinpath(dir, "nodata3d_xy.h5")
        _write_mic(legacy, Matrix{Float32}[]; maps = maps3, maps_xy = true)
        @test_throws ArgumentError load_mic_h5_calibration(legacy)
        # a rank-1 map
        vec1 = (offset = fill(1.0f0, 5), variance = fill(1.0f0, 5), gain = fill(1.0f0, 5))
        v = joinpath(dir, "nodata1d.h5")
        _write_mic(v, Matrix{Float32}[]; maps = vec1)
        @test_throws ArgumentError load_mic_h5_calibration(v)
        # 2-D maps without data still load (here by the SeqSR PC writer's [y, x] rule)
        ok = joinpath(dir, "nodata2d.h5")
        _write_mic(
            ok, Matrix{Float32}[]; maps = _layout_maps(), writer = "MicroscopeSeqSR 0.1.0-DEV"
        )
        @test load_mic_h5_calibration(ok).offset == _layout_maps().offset
    end
end

@testset "has_calibration needs datasets, not groups" begin
    mktempdir() do dir
        for entry in ("CCDOffset", "CCDVar", "Gain")
            path = joinpath(dir, "group_$entry.h5")
            _write_mic(path, [_layout_yx()]; maps = _layout_maps(), tag = "y,x,frame")
            HDF5.h5open(path, "r+") do f
                HDF5.delete_object(f, "Calibration/$entry")
                HDF5.create_group(f, "Calibration/$entry")
            end
            @test !load_mic_h5_info(path).has_calibration
            @test_throws ArgumentError build_camera_from_mic_h5(path; pixel_size = 0.1)
            @test_throws ArgumentError load_mic_h5_calibration(path)
        end
    end
end

@testset "load_mic_h5 with no readable selected block is an ArgumentError" begin
    mktempdir() do dir
        # Data0001 is a group without its dataset; Data0002 is fine but max_blocks = 1 leaves it out
        path = joinpath(dir, "first_unreadable.h5")
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            HDF5.create_group(g, "Data0001")
            g["Data0002"] = rand(UInt16, 4, 4, 3)
        end
        skipped = r"skipping unreadable data block \"Data0001\""
        err = @test_logs (:warn, skipped) match_mode = :any try
            load_mic_h5(path; max_blocks = 1)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("no selected data block", err.msg)
        # without max_blocks the readable block loads
        images, _ = @test_logs (:warn, skipped) match_mode = :any load_mic_h5(path)
        @test size(images) == (4, 4, 3)
        # no data block at all
        empty = joinpath(dir, "no_blocks.h5")
        HDF5.h5open(f -> HDF5.create_group(f, "Channel01/Zposition001"), empty, "w")
        err = try
            load_mic_h5(empty)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("no selected data block", err.msg)
    end
end

# Review round 2 of release 0.1.1: each of these fails on 1d46789.

@testset "a scalar calibration map is an ArgumentError naming the map" begin
    mktempdir() do dir
        maps = _layout_maps()
        path = joinpath(dir, "scalar_map.h5")
        _write_mic(path, Matrix{Float32}[]; maps = maps, writer = "MicroscopeSeqSR 0.1.0-DEV")
        HDF5.h5open(path, "r+") do f
            HDF5.delete_object(f, "Calibration/CCDOffset")
            f["Calibration/CCDOffset"] = "not a map"
        end
        err = try
            load_mic_h5_calibration(path)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("Calibration/CCDOffset", err.msg) && occursin("2-D", err.msg)
    end
end

@testset "a calibration entry that is a group is reported as not a dataset" begin
    mktempdir() do dir
        path = joinpath(dir, "group_gain.h5")
        _write_mic(path, [_layout_yx()]; maps = _layout_maps(), tag = "y,x,frame")
        HDF5.h5open(path, "r+") do f
            HDF5.delete_object(f, "Calibration/Gain")
            HDF5.create_group(f, "Calibration/Gain")
            HDF5.create_group(f, "Calibration/provenance")   # another entry does not matter
        end
        err = try
            load_mic_h5_calibration(path)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("not datasets: Calibration/Gain", err.msg) && !occursin("missing", err.msg)
        # with all three datasets, an extra group in the folder leaves the calibration valid
        ok = joinpath(dir, "extra_group.h5")
        _write_mic(ok, [_layout_yx()]; maps = _layout_maps(), tag = "y,x,frame")
        HDF5.h5open(f -> HDF5.create_group(f, "Calibration/provenance"), ok, "r+")
        @test load_mic_h5_info(ok).has_calibration
        @test build_camera_from_mic_h5(ok; pixel_size = 0.1) isa SCMOSCamera
    end
end

@testset "a selected block that is not 2-D or 3-D is skipped as unreadable" begin
    mktempdir() do dir
        path = joinpath(dir, "rank1_first.h5")
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            g["Data0001"] = rand(UInt16, 4)                 # one dimension: no image
            g["Data0002"] = rand(UInt16, 4, 4, 3)
        end
        skipped = r"skipping unreadable data block \"Data0001\""
        # only the unusable block is selected: the ArgumentError, never a BoundsError
        err = @test_logs (:warn, skipped) match_mode = :any try
            load_mic_h5(path; max_blocks = 1)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("no selected data block", err.msg)
        # with the good second block selected too, it loads and the first is warned about
        images, indices = @test_logs (:warn, skipped) match_mode = :any load_mic_h5(path)
        @test size(images) == (4, 4, 3) && all(==(1), indices)
        info = @test_logs (:warn, skipped) match_mode = :any load_mic_h5_info(path)
        @test info.n_blocks == 2 && info.frames_per_block == [3] && info.n_frames == 3
        # a four-dimensional block is no image stack either
        path4 = joinpath(dir, "rank4.h5")
        HDF5.h5open(path4, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            g["Data0001"] = rand(UInt16, 4, 4, 3, 2)
            g["Data0002"] = rand(UInt16, 4, 4, 3)
        end
        info4 = @test_logs (:warn, skipped) match_mode = :any load_mic_h5_info(path4)
        @test info4.frames_per_block == [3]
        err = @test_logs (:warn, skipped) match_mode = :any try
            load_mic_h5(path4; max_blocks = 1)
        catch e
            e
        end
        @test err isa ArgumentError
    end
end

# Review round 3 of release 0.1.1: the first two fail on 310fc4a; the third pins the calibration
# layout rule, which 310fc4a already followed (only its documentation was wrong).

@testset "load_mic_h5_info reports the size of a file whose only block is 2-D" begin
    mktempdir() do dir
        frame = Float32[10y + x for y in 1:2, x in 1:3]
        for (name, kw) in (("tagged", (tag = "y,x",)), ("legacy", (stored_xy = true,)))
            path = joinpath(dir, "one2d_$name.h5")
            _write_mic(path, [frame]; kw...)
            info = @test_logs load_mic_h5_info(path)
            @test (info.height, info.width) == (2, 3)
            # the 2-D block is one frame, as load_mic_h5 reads it
            @test info.n_blocks == 1 && info.n_frames == 1 && info.frames_per_block == [1]
            @test size(load_mic_h5(path)[1]) == (2, 3, 1)
        end
    end
end

@testset "load_mic_h5_block refuses a block that is neither 2-D nor 3-D" begin
    mktempdir() do dir
        for (name, kw) in (
                ("tagged", (tag = "y,x,frame",)), ("legacy", NamedTuple()),
                ("writer", (writer = "MicroscopeSeqSR 0.1.0-DEV",)),
            )
            for (rank, arr) in ((1, rand(UInt16, 4)), (4, rand(UInt16, 4, 4, 3, 2)))
                path = joinpath(dir, "rank$(rank)_$name.h5")
                HDF5.h5open(path, "w") do f
                    md = HDF5.create_group(f, "Metadata")
                    haskey(kw, :writer) && (HDF5.attrs(md)["Writer"] = kw.writer)
                    g = HDF5.create_group(f, "Channel01/Zposition001")
                    g["Data0001"] = arr
                    g["Data0002"] = rand(UInt16, 4, 4, 3)
                    haskey(kw, :tag) && (HDF5.attrs(g["Data0001"])["dimension_order"] = kw.tag)
                end
                err = try
                    load_mic_h5_block(path, 1)
                catch e
                    e
                end
                @test err isa ArgumentError && occursin("Data0001", err.msg)
                @test size(load_mic_h5_block(path, 2)) == (4, 4, 3)
            end
        end
    end
end

@testset "untagged calibration maps take the layout of the first 2-D or 3-D data block" begin
    mktempdir() do dir
        path = joinpath(dir, "rank1_first.h5")
        maps = _layout_maps()
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            g["Data0001"] = rand(UInt16, 4)
            HDF5.attrs(g["Data0001"])["dimension_order"] = "y,x"
            g["Data0002"] = UInt16.(_layout_xy(_layout_yx()))
            HDF5.attrs(g["Data0002"])["dimension_order"] = "x,y,frame"
            cg = HDF5.create_group(f, "Calibration")
            for (k, m) in (("CCDOffset", maps.offset), ("CCDVar", maps.variance), ("Gain", maps.gain))
                cg[k] = permutedims(m)         # stored [x, y], untagged
            end
        end
        cal = load_mic_h5_calibration(path)
        @test cal.offset == maps.offset       # taken from Data0002's "x,y,frame", not the rank-1 tag
    end
end

# 0.1.2-DEV: load_mic_h5 and load_mic_h5_info read the same blocks. Fails on 3fef30b, where
# load_mic_h5_info skipped a 2-D block that load_mic_h5 reads as one frame.

@testset "frames_per_block of load_mic_h5_info lines up with dataset_indices of load_mic_h5" begin
    mktempdir() do dir
        path = joinpath(dir, "aligned.h5")
        b1, frame, b4 = _layout_yx(2), _layout_yx(1)[:, :, 1] .+ 5000.0f0, _layout_yx(3) .+ 9000.0f0
        HDF5.h5open(path, "w") do f
            g = HDF5.create_group(f, "Channel01/Zposition001")
            for (dk, b, tag) in (
                    ("Data0001", b1, "y,x,frame"), ("Data0003", frame, "y,x"),
                    ("Data0004", b4, "y,x,frame"),
                )
                g[dk] = round.(UInt16, b)
                HDF5.attrs(g[dk])["dimension_order"] = tag
            end
            HDF5.create_group(g, "Data0002")      # a group without its dataset: skipped
        end
        skipped2 = r"skipping unreadable data block \"Data0002\""
        # exactly the skipped block's warning: none for the 2-D block
        images, indices = @test_logs (:warn, skipped2) load_mic_h5(path)
        info = @test_logs (:warn, skipped2) load_mic_h5_info(path)
        @test images == cat(b1, reshape(frame, 5, 7, 1), b4; dims = 3)
        @test info.n_blocks == 4
        @test sum(info.frames_per_block) == info.n_frames == size(images, 3)
        @test length(info.frames_per_block) == maximum(indices)
        for k in eachindex(info.frames_per_block)
            @test count(==(k), indices) == info.frames_per_block[k]
        end
    end
end

# Review round 1 of pull request 11: fails on HDF5.jl 0.16.10 before the fix, where reading no
# frames throws.

@testset "smart_h5_to_array with max_frames below 1 returns an empty stack" begin
    mktempdir() do dir
        yx = _layout_yx()
        for (name, stored, tag) in (
                ("tagged", yx, "y,x,frame"), ("untagged", _layout_xy(yx), nothing),
            )
            path = joinpath(dir, "smart_$name.h5")
            _write_smart(path, stored; tag = tag)
            for m in (0, -1, -5)
                data, info = smart_h5_to_array(path; max_frames = m)
                @test data isa Array{UInt16, 3}
                @test size(data) == (_LAYOUT_NY, _LAYOUT_NX, 0)
                @test info.nframes == 3
            end
        end
    end
end
