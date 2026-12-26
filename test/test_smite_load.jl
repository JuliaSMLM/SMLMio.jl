# SMITE loading. Each fixture has the layout of a SMITE results file: per-localization columns
# n x 1, scalars Float64, fields SMITE did not compute 0 x 0.
using SMLMio, Test
using SMLMCore: SMLMCore, IdealCamera, BasicSMLD, Emitter2DFit, Emitter3DFit, get_pixel_centers
using HDF5: HDF5
using MAT: matread, matwrite

col(v) = reshape(collect(v), :, 1)

function smite_smd(n::Int=3; pixel_size=0.1, xsize=64.0, ysize=64.0)
    return Dict{String,Any}(
        "X" => col(Float32.(10 .+ 30 .* (0:n-1) ./ max(n - 1, 1))), "Y" => col(Float32.(5 .+ 45 .* (0:n-1) ./ max(n - 1, 1))),
        "X_SE" => col(fill(0.2f0, n)), "Y_SE" => col(fill(0.3f0, n)),
        "Photons" => col(fill(1000.0f0, n)), "Bg" => col(fill(5.0f0, n)),
        "Photons_SE" => col(fill(30.0f0, n)), "Bg_SE" => col(fill(0.5f0, n)),
        "FrameNum" => col(Float64.(1:n)), "DatasetNum" => col(ones(n)), "ConnectID" => col(Float64.(1:n)),
        "PValue" => col(fill(0.5f0, n)), "ThreshFlag" => col(zeros(UInt32, n)),
        "DriftX" => zeros(Float32, 100, 1), "Z" => zeros(0, 0), "Z_SE" => zeros(0, 0), "ZOffset" => zeros(0, 0),
        "NDims" => 2.0, "NFrames" => 100.0, "NDatasets" => 1.0, "PixelSize" => pixel_size,
        "XSize" => xsize, "YSize" => ysize)
end

# The same with SMITE's 3D columns: Z and Z_SE in microns, NDims 3.
function smite_smd_3d(n::Int=3; kwargs...)
    s = smite_smd(n; kwargs...)
    s["Z"] = col(Float32.(-0.4 .+ 0.8 .* (0:n-1) ./ max(n - 1, 1)))
    s["Z_SE"] = col(fill(0.04f0, n))
    s["NDims"] = 3.0
    return s
end

write_smd(dir, name, s) = (matwrite(joinpath(dir, name), Dict("SMD" => s)); SmiteSMD(dir, name))

# An emitter type with no id at all, for the save's row check.
struct NoId <: SMLMCore.AbstractEmitter
    x::Float64; y::Float64; photons::Float64; bg::Float64; σ_x::Float64; σ_y::Float64
    σ_photons::Float64; σ_bg::Float64; frame::Int; dataset::Int; track_id::Int
end
NoId(e) = NoId(e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_photons, e.σ_bg, e.frame, e.dataset, e.track_id)

# An emitter type whose id is a string, for the save's row check.
struct StrId <: SMLMCore.AbstractEmitter
    x::Float64; y::Float64; photons::Float64; bg::Float64; σ_x::Float64; σ_y::Float64
    σ_photons::Float64; σ_bg::Float64; frame::Int; dataset::Int; track_id::Int; id::String
end
StrId(e) = StrId(e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_photons, e.σ_bg, e.frame, e.dataset,
                 e.track_id, string(e.id))
quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

@testset "SMITE loading" begin
    @testset "pixels load as microns" begin
        # SMITE: X, Y, X_SE, Y_SE in pixels, (1, 1) the camera's corner; Z, Z_SE microns.
        mktempdir() do dir
            px = 0.108
            for three_d in (false, true)
                s = three_d ? smite_smd_3d(3; pixel_size=px) : smite_smd(3; pixel_size=px)
                three_d && (s["ZSize"] = 1.0)   # present here; its absence is tested below
                smd = write_smd(dir, "units$three_d.mat", s)
                smld = three_d ? load_smite_3d(smd) : load_smite_2d(smd)
                es = smld.emitters
                @test [e.x for e in es] ≈ (vec(s["X"]) .- 1) .* px
                @test [e.y for e in es] ≈ (vec(s["Y"]) .- 1) .* px
                @test [e.σ_x for e in es] ≈ vec(s["X_SE"]) .* px
                @test [e.σ_y for e in es] ≈ vec(s["Y_SE"]) .* px
                @test [e.photons for e in es] ≈ vec(s["Photons"])
                if three_d
                    @test [e.z for e in es] ≈ vec(s["Z"])
                    @test [e.σ_z for e in es] ≈ vec(s["Z_SE"])
                end
                edges = smld.camera.pixel_edges_x
                @test all(e -> edges[1] <= e.x <= edges[end], es)
            end
            # The center of the camera's first pixel is SMITE's (1.5, 1.5).
            s = smite_smd(2; pixel_size=px)
            s["X"] = col(Float32[1.5, 64.5]); s["Y"] = col(Float32[1.5, 64.5])
            smld = load_smite_2d(write_smd(dir, "corner.mat", s))
            cx, cy = get_pixel_centers(smld.camera)
            @test smld.emitters[1].x ≈ cx[1]
            @test smld.emitters[1].y ≈ cy[1]
            @test smld.emitters[2].x ≈ cx[end]
            @test smld.emitters[2].y ≈ cy[end]
        end
    end

    @testset "a spot lies where its recording's images show it" begin
        # A spot at (X, Y) drawn as SMITE's fit and simulator model it: in the array SMITE fits, X along
        # the second dimension, the pixel of index k (from 1) covers k to k + 1. The same array goes into
        # a MIC file, stored [y, x] (tagged) or [x, y] (untagged, as MATLAB wrote it). The loaded
        # position must be the centroid of the loaded image, whose pixel centers are SMLMCore's, and the
        # guide's pixel ("Positions on a recording's images") the brightest one.
        gauss(k, m) = sum(u -> exp(-(k + u - m)^2 / (2 * 1.3^2)), 0.005:0.01:0.995) / 100
        ny, nx, px, X, Y = 31, 45, 0.1, 30.8, 12.3
        stored = [round(UInt16, 6000 * gauss(r, Y) * gauss(c, X)) for r in 1:ny, c in 1:nx, _ in 1:1]
        s = smite_smd(1; pixel_size=px)
        s["X"], s["Y"], s["XSize"], s["YSize"] = X, Y, Float64(nx), Float64(ny)
        mktempdir() do dir
            smld = load_smite_2d(write_smd(dir, "spot.mat", s))
            e = smld.emitters[1]
            for tag in ("y,x,frame", nothing)
                raw = joinpath(dir, "raw-$(tag === nothing).h5")
                HDF5.h5open(raw, "w") do f
                    f["Channel01/Zposition001/Data0001"] = stored
                    tag === nothing || (HDF5.attrs(f["Channel01/Zposition001/Data0001"])["dimension_order"] = tag)
                end
                images, _ = load_mic_h5(raw)
                im = Float64.(images[:, :, 1])
                cx, cy = get_pixel_centers(IdealCamera(size(im, 2), size(im, 1), px))
                centroid = (sum(im .* cx') / sum(im), sum(im .* cy) / sum(im))
                at = tag === nothing ? (e.y, e.x) : (e.x, e.y)     # exchanged for frames stored [x, y]
                @test all(abs.(centroid .- at) .< px / 100)
                row, column = tag === nothing ? (e.x, e.y) : (e.y, e.x)
                @test Tuple(argmax(im)) == (ceil(Int, row / px), ceil(Int, column / px))
            end
        end
    end

    @testset "the guide's way from a localization to its pixel" begin
        # One spot in frames 2, 4 and 6 of two blocks, fitted by SMITE in those frames and in a region that
        # starts at row 5, column 9, then drift corrected: X and Y count from the region, less the drift.
        ny, nx, px, row1, column1, frame1, step = 31, 45, 0.1, 5, 9, 2, 2
        spots = [(20, 30), (12, 17), (9, 40), (25, 22), (14, 33), (27, 11)]     # row, column as stored
        drift = [0.0 3.4; 1.7 -2.3; -1.2 4.1]                                   # frame by dataset
        stored = [zeros(UInt16, ny, nx, 6) for _ in 1:2]
        s = smite_smd(6; pixel_size=px, xsize=30.0, ysize=25.0)
        frame, dataset = repeat(1:3, 2), repeat(1:2; inner=3)
        for (n, (r, c)) in enumerate(spots)
            stored[dataset[n]][r, c, 2frame[n]] = 100 + n
            s["Y"][n] = r + 0.5 - (row1 - 1) - 2drift[frame[n], dataset[n]]
            s["X"][n] = c + 0.5 - (column1 - 1) - drift[frame[n], dataset[n]]
        end
        merge!(s, Dict("FrameNum" => col(Float64.(frame)), "DatasetNum" => col(Float64.(dataset)), "NFrames" => 3.0,
                       "NDatasets" => 2.0, "DriftX" => drift, "DriftY" => 2drift))
        mktempdir() do dir
            smld = load_smite_2d(write_smd(dir, "region.mat", s))
            for tag in ("y,x,frame", nothing)
                raw = joinpath(dir, "region-$(tag === nothing).h5")
                HDF5.h5open(raw, "w") do f
                    for d in 1:2
                        name = "Channel01/Zposition001/Data000$d"
                        f[name] = stored[d]
                        tag === nothing || (HDF5.attrs(f[name])["dimension_order"] = tag)
                    end
                end
                images, dataset_indices = load_mic_h5(raw)
                px, DriftX, DriftY = (smld.metadata[key] for key in ("pixel_size", "DriftX", "DriftY"))
                found = map(smld.emitters) do e
                    X = e.x / px + (isempty(DriftX) ? 0 : DriftX[e.frame, e.dataset])
                    Y = e.y / px + (isempty(DriftY) ? 0 : DriftY[e.frame, e.dataset])
                    i, j = ceil(Int, Y) + row1 - 1, ceil(Int, X) + column1 - 1
                    k = findfirst(==(e.dataset), dataset_indices) + frame1 - 1 + (e.frame - 1) * step
                    tag === nothing ? images[j, i, k] : images[i, j, k]
                end
                @test found == 100 .+ (1:6)
            end
        end
    end

    @testset "files 0.1.0 and 0.1.1 saved load as they were saved" begin
        # What those versions wrote for data made in Julia: X = x / px + 0.5, columns as Julia vectors
        # (one HDF5 dimension), these fields and not the field SMLMio
        px, x, y = 0.1, [1.05, 2.05], [3.05, 0.05]
        old = Dict{String,Any}("X" => x ./ px .+ 0.5, "Y" => y ./ px .+ 0.5, "X_SE" => [0.2, 0.2], "Y_SE" => [0.3, 0.3],
            "Photons" => [900.0, 800.0], "Photons_SE" => [30.0, 30.0], "Bg" => [5.0, 5.0], "Bg_SE" => [0.5, 0.5],
            "FrameNum" => [1.0, 2.0], "DatasetNum" => [1.0, 1.0], "ConnectID" => [0.0, 0.0], "NFrames" => 5.0,
            "NDatasets" => 1.0, "XSize" => 64.0, "YSize" => 48.0, "PixelSize" => px, "NDims" => 2.0)
        said = r"looks like a file SMLMio 0.1.0 or 0.1.1 saved from localizations made in Julia"
        positions(smld) = ([e.x for e in smld.emitters], [e.y for e in smld.emitters])
        mktempdir() do dir
            write(name, s; others...) = (matwrite(joinpath(dir, name), Dict("SMD" => s, (string(k) => v for (k, v) in others)...)); SmiteSMD(dir, name))
            z = merge(old, Dict("Z" => [0.1, 0.2], "Z_SE" => [0.04, 0.04], "NDims" => 3.0))
            more = merge(old, Dict("analysis_date" => "today"))
            drift = merge(old, Dict("DriftX" => zeros(5, 1)))      # a field of SMITE's, but not both it always writes
            for (load, s) in ((load_smite_2d, old), (load_smite_2d, more), (load_smite_2d, drift), (load_smite_3d, z))
                smld = @test_logs (:warn, said) load(write("old.mat", s))
                @test all(positions(smld) .≈ (x, y))
                # Saved again, it is by the new rule and has the field SMLMio
                save_smite(smld, dir, "again.mat")
                again = @test_logs load(SmiteSMD(dir, "again.mat"))
                @test all(positions(again) .≈ (x, y))
            end
            # By SMITE's rule, without a warning: SMITE's data that they loaded and saved, a file without
            # one of the fields they wrote, and one with the field SMLMio
            byrule = (x .- px / 2, y .- px / 2)
            smite = merge(old, Dict("DriftX" => zeros(5, 1), "ZOffset" => zeros(0, 0)))
            matlab = Dict{String,Any}(k => v isa Vector ? col(v) : v for (k, v) in old)
            fewer = filter(kv -> first(kv) != "NDims", old)
            for smd in (write("smite.mat", smite), write("fewer.mat", fewer), write("marked.mat", merge(old, Dict("SMLMio" => "0.1.2"))))
                @test all(positions(@test_logs load_smite_2d(smd)) .≈ byrule)
            end
            # The same fields as MATLAB writes them (two dimensions): SMITE's rule, with a warning, since
            # MATLAB may have saved an old file again
            again = r"has the fields SMLMio writes and not SMITE's others, and loads by SMITE's rule"
            smld = @test_logs (:warn, again) load_smite_2d(write("matlab.mat", matlab))
            @test all(positions(smld) .≈ byrule)
            save_smite(smld, dir, "fresh.mat")
            fresh = matread(joinpath(dir, "fresh.mat"))
            @test collect(keys(fresh)) == ["SMD"] && fresh["SMD"]["SMLMio"] == string(pkgversion(SMLMio))
            # The field belongs to its own SMD: an old SMD in one file with a new one is still an old one,
            # under any name, and beside a variable SMLMio too
            beside = write("beside.mat", fresh["SMD"]; OldSMD=old, SMLMio="0.1.2")
            @test all(positions(@test_logs load_smite_2d(beside)) .≈ byrule)
            smld = @test_logs (:warn, said) load_smite_2d(SmiteSMD(dir, "beside.mat", "OldSMD"))
            @test all(positions(smld) .≈ (x, y))
            # It is not metadata: a load leaves it out, and a save writes this version's own
            smld = load_smite_2d(beside)
            @test !haskey(smld.metadata, "SMLMio")
            smld.metadata["SMLMio"] = "mine"
            save_smite(smld, dir, "mine.mat")
            @test matread(joinpath(dir, "mine.mat"))["SMD"]["SMLMio"] == string(pkgversion(SMLMio))
        end
    end

    @testset "fields without one value per localization" begin
        mktempdir() do dir
            # Older SMITE versions wrote Photons_SE and Bg_SE with one value per dataset:
            # they load as NaN with a warning, raw values kept in metadata.
            s = smite_smd(5)
            s["NDatasets"] = 2.0
            s["Photons_SE"] = col(Float32[31, 32]); s["Bg_SE"] = col(Float32[0.6, 0.7])
            smd = write_smd(dir, "perdataset.mat", s)
            @test_logs (:warn, r"Photons_SE, Bg_SE do not hold one value per localization") load_smite_2d(smd)
            smld = quiet(() -> load_smite_2d(smd))
            @test length(smld.emitters) == 5
            @test all(e -> isnan(e.σ_photons) && isnan(e.σ_bg), smld.emitters)
            @test vec(smld.metadata["Photons_SE"]) == Float32[31, 32]
            @test vec(smld.metadata["Bg_SE"]) == Float32[0.6, 0.7]
            @test smld.metadata["smite_defaulted_fields"] == ["Photons_SE", "Bg_SE"]
            @test [e.photons for e in smld.emitters] ≈ vec(s["Photons"])
            # Empty (not computed) Photons_SE and Bg_SE: NaN, no warning.
            s = smite_smd(4)
            s["Photons_SE"] = zeros(0, 0); s["Bg_SE"] = zeros(0, 0)
            smld = @test_logs load_smite_2d(write_smd(dir, "emptyse.mat", s))
            @test all(e -> isnan(e.σ_photons) && isnan(e.σ_bg), smld.emitters)
            # ConnectID is empty before frame connection: track_id 0, no warning.
            s = smite_smd(4)
            s["ConnectID"] = zeros(UInt32, 0, 0)
            smld = @test_logs load_smite_2d(write_smd(dir, "noconnect.mat", s))
            @test [e.track_id for e in smld.emitters] == zeros(Int, 4)
            @test smld.metadata["smite_defaulted_fields"] == ["ConnectID"]
            # No DatasetNum: dataset 1.
            s = smite_smd(3)
            delete!(s, "DatasetNum")
            smld = load_smite_2d(write_smd(dir, "nodataset.mat", s))
            @test [e.dataset for e in smld.emitters] == [1, 1, 1]
            # The same in 3D.
            s = smite_smd_3d(3)
            s["ZSize"] = 1.0
            s["ConnectID"] = zeros(UInt32, 0, 0); s["Bg_SE"] = zeros(0, 0)
            smld = load_smite_3d(write_smd(dir, "noconnect3d.mat", s))
            @test [e.track_id for e in smld.emitters] == [0, 0, 0]
            @test all(e -> isnan(e.σ_bg), smld.emitters)
            # A required field of the wrong length is an error naming it.
            s = smite_smd(3)
            s["Photons"] = col(Float32[1000, 1000])
            @test_throws r"Photons holds 2 values for 3 localizations" load_smite_2d(write_smd(dir, "short.mat", s))
        end
    end

    @testset "pixel size from the file or the caller, never assumed" begin
        mktempdir() do dir
            # No PixelSize, or an empty one: the caller passes pixel_size; nothing is assumed.
            for (name, pxfield) in (("absent", nothing), ("empty", zeros(0, 0)))
                s = smite_smd(3)
                pxfield === nothing ? delete!(s, "PixelSize") : (s["PixelSize"] = pxfield)
                smd = write_smd(dir, "px$name.mat", s)
                @test_throws r"no PixelSize; pass pixel_size" load_smite_2d(smd)
                smld = load_smite_2d(smd; pixel_size=0.108)
                @test [e.x for e in smld.emitters] ≈ (vec(s["X"]) .- 1) .* 0.108
                @test smld.camera.pixel_edges_x[end] ≈ 64 * 0.108
                @test smld.metadata["pixel_size"] == 0.108
                s3 = smite_smd_3d(3); s3["ZSize"] = 1.0
                pxfield === nothing ? delete!(s3, "PixelSize") : (s3["PixelSize"] = pxfield)
                smld = load_smite_3d(write_smd(dir, "px3$name.mat", s3); pixel_size=0.108)
                @test [e.y for e in smld.emitters] ≈ (vec(s3["Y"]) .- 1) .* 0.108
            end
            # The file's PixelSize wins; a different pixel_size is an error, the same one is fine.
            smd = write_smd(dir, "pxfile.mat", smite_smd(3; pixel_size=0.0978))
            @test load_smite_2d(smd; pixel_size=0.0978).camera.pixel_edges_x[2] ≈ 0.0978
            @test_throws r"PixelSize 0.0978 µm, but pixel_size = 0.1" load_smite_2d(smd; pixel_size=0.1)
            s = smite_smd(3); delete!(s, "PixelSize")
            @test_throws r"not positive" load_smite_2d(write_smd(dir, "pxneg.mat", s); pixel_size=-0.1)
            # A single-precision PixelSize matches the decimal it was written from.
            smd = write_smd(dir, "px32.mat", smite_smd(3; pixel_size=0.0978f0))
            @test load_smite_2d(smd; pixel_size=0.0978).camera.pixel_edges_x[2] ≈ 0.0978 rtol = 1e-6
            @test_throws r"but pixel_size = 0.1" load_smite_2d(smd; pixel_size=0.1)
        end
    end

    @testset "load_smite_2d on a 3D file says it leaves out Z" begin
        mktempdir() do dir
            smd = write_smd(dir, "three.mat", smite_smd_3d(3))
            @test_logs (:warn, r"Z for each localization.*load_smite_3d") load_smite_2d(smd)
            smld = quiet(() -> load_smite_2d(smd))
            @test smld.emitters[1] isa Emitter2DFit
            @test haskey(smld.metadata, "Z")
            @test_logs load_smite_2d(write_smd(dir, "two.mat", smite_smd(3)))   # 2D: no warning
            # Z without Z_SE: load_smite_3d could not load it, so no advice to
            s3 = smite_smd_3d(3); s3["Z_SE"] = zeros(0, 0)
            @test_logs load_smite_2d(write_smd(dir, "zonly.mat", s3))
            # nor with a Z_SE that is not numbers, which load_smite_3d refuses
            s3 = smite_smd_3d(3); s3["Z_SE"] = Any["bad", "bad", "bad"]
            @test_logs load_smite_2d(write_smd(dir, "zsetext.mat", s3))
            # Saved, the Z kept in metadata goes back with its rows, and the file says 3D.
            save_smite(smld, dir, "three-saved.mat")
            saved = matread(joinpath(dir, "three-saved.mat"))["SMD"]
            @test saved["NDims"] == 3
            @test load_smite_3d(SmiteSMD(dir, "three-saved.mat")).emitters[2].z ≈ 0.0 atol = 1e-6
        end
    end

    @testset "a file without the variable" begin
        mktempdir() do dir
            matwrite(joinpath(dir, "array.mat"), Dict("SMD" => [1.0, 2.0]))
            @test_throws r"SMD is not a structure" load_smite_2d(SmiteSMD(dir, "array.mat"))
            matwrite(joinpath(dir, "other.mat"), Dict("SMR" => Dict("X" => [1.0])))
            @test_throws r"other.mat has no variable SMD" load_smite_2d(SmiteSMD(dir, "other.mat"))
            # The file was closed: it can be written again in the same session.
            es = [Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5)]
            save_smite(BasicSMLD(es, IdealCamera(1:64, 1:64, 0.1), 1, 1, Dict{String,Any}()), dir, "other.mat")
            @test length(load_smite_2d(SmiteSMD(dir, "other.mat")).emitters) == 1
        end
    end

    @testset "a required field that is not numeric" begin
        mktempdir() do dir
            s = smite_smd(2); s["X"] = "not a number"
            @test_throws r"X is not numeric" load_smite_2d(write_smd(dir, "text.mat", s))
        end
    end

    @testset "a field stored as a cell of numbers loads as a column" begin
        # MATLAB keeps single and double values together in a cell, which MAT reads as an array
        # of Any; SMLMData 0.7.1 loaded such a column, and save_smite 0.1.0 could write one.
        mktempdir() do dir
            s = smite_smd(2)
            s["Photons"] = Any[Float32(200.0), 500.0]               # a row cell
            s["X"] = reshape(Any[10.0f0, 40.0], :, 1)               # a column cell
            s["FrameNum"] = Any[1.0, 2.0]
            s["Bg_SE"] = Any[Float32(1.5), 2.5]                     # an optional field
            s["ConnectID"] = Any[3.0, true]
            smld = load_smite_2d(write_smd(dir, "cells.mat", s))
            @test [e.photons for e in smld.emitters] == [200.0, 500.0]
            @test [e.x for e in smld.emitters] ≈ ([10.0, 40.0] .- 1) .* 0.1
            @test [e.frame for e in smld.emitters] == [1, 2]
            @test [e.σ_bg for e in smld.emitters] == [1.5, 2.5]
            @test [e.track_id for e in smld.emitters] == [3, 1]
            @test smld.metadata["smite_row_photons"] == [200.0, 500.0]
            # 3D: Z and Z_SE as cells
            s3 = smite_smd_3d(2); s3["Z"] = Any[Float32(-0.25), 0.5]; s3["Z_SE"] = Any[0.04, Float32(0.05)]
            smld3 = load_smite_3d(write_smd(dir, "cells3.mat", s3))
            @test [e.z for e in smld3.emitters] == [-0.25, 0.5]
            @test [e.σ_z for e in smld3.emitters] ≈ [0.04, 0.05]
            # Each value keeps its stored type: no promotion that rounds (an Int64 with a Float32
            # would become Float32) or fails (Int64 with UInt64)
            s = smite_smd(2)
            s["FrameNum"] = Any[Int64(16_777_217), 1.0f0]
            s["Photons"] = Any[Int64(16_777_217), 1.0f0]
            s["ConnectID"] = Any[Int64(-1), UInt64(3)]
            smld = load_smite_2d(write_smd(dir, "cellexact.mat", s))
            @test [e.frame for e in smld.emitters] == [16_777_217, 1]
            @test smld.metadata["smite_row_frames"] == [16_777_217, 1]
            @test [e.photons for e in smld.emitters] == [16_777_217.0, 1.0]
            @test [e.track_id for e in smld.emitters] == [-1, 3]
            if Sys.WORD_SIZE == 64
                s = smite_smd(2); s["ConnectID"] = Any[Int64(2)^53 + 1, 2.0]
                @test [e.track_id for e in load_smite_2d(write_smd(dir, "cellbig.mat", s)).emitters] ==
                      [Int64(2)^53 + 1, 2]
            end
            # Complex values in a cell are screened as in a numeric column
            s = smite_smd(2); s["Bg"] = Any[5.0, ComplexF64(5, 1)]
            @test [e.id for e in quiet(() -> load_smite_2d(write_smd(dir, "cellc.mat", s))).emitters] == [1]
            s = smite_smd(3); s["X"] = Any[10.0, ComplexF32(20, 1), Int64(30)]
            @test [e.id for e in quiet(() -> load_smite_2d(write_smd(dir, "cellcx.mat", s))).emitters] == [1, 3]
            # Text in an optional field is an error too, not a column of defaults; an empty one
            # is a field SMITE left empty
            for (key, v) in (("ConnectID", "x"), ("Bg_SE", "bad"), ("Photons_SE", "per dataset"))
                s = smite_smd(2); s[key] = v
                @test_throws Regex("$key is not numeric") load_smite_2d(write_smd(dir, "opttext_$key.mat", s))
            end
            s = smite_smd(2); s["ConnectID"] = ""
            smld = load_smite_2d(write_smd(dir, "optempty.mat", s))
            @test [e.track_id for e in smld.emitters] == [0, 0]
            @test "ConnectID" in smld.metadata["smite_defaulted_fields"]
            # A 3D file with cell Z and Z_SE, loaded in 2D (Z kept in metadata) and saved, writes
            # them as number columns, so the saved 3D file loads
            s3 = smite_smd_3d(2); s3["Z"] = Any[0.25f0, 0.5]; s3["Z_SE"] = Any[0.04, Float32(0.05)]
            smld = quiet(() -> load_smite_2d(write_smd(dir, "cellz.mat", s3)))
            save_smite(smld, dir, "cellz-saved.mat")
            saved = matread(joinpath(dir, "cellz-saved.mat"))["SMD"]
            @test saved["Z"] isa AbstractArray{Float64} && saved["Z_SE"] isa AbstractArray{Float64}
            @test saved["NDims"] == 3
            @test [e.z for e in load_smite_3d(SmiteSMD(dir, "cellz-saved.mat")).emitters] == [0.25, 0.5]
            # Other per-localization fields keep their MATLAB class: SMITE's IndSMD is a cell, one
            # entry per localization (even of one index), and ThreshFlag uint32; after a filter too
            s3 = smite_smd(3); s3["IndSMD"] = Any[1.0, [2.0, 3.0], 4.0]
            smld = load_smite_2d(write_smd(dir, "indsmd.mat", s3))
            @test "IndSMD" in smld.metadata["smite_per_localization_fields"]
            kept = SmiteSMLD{Float64,eltype(smld.emitters)}(smld.emitters[[1, 3]], smld.camera,
                                                             smld.n_frames, smld.n_datasets, smld.metadata)
            save_smite(kept, dir, "indsmd-saved.mat")
            saved = matread(joinpath(dir, "indsmd-saved.mat"))["SMD"]
            @test saved["IndSMD"] isa AbstractArray{Any} && vec(saved["IndSMD"]) == Any[1.0, 4.0]
            @test eltype(saved["ThreshFlag"]) == UInt32
            # An unfilled cell element, which MAT reads as an empty array of element type Union{}
            # and cannot write, is written as an empty double array; the cell keeps its shape
            smld.metadata["IndSMD"] = Any[Matrix{Union{}}(undef, 0, 0), [2.0, 3.0], 4.0]
            save_smite(kept, dir, "indsmd-empty.mat")
            saved = matread(joinpath(dir, "indsmd-empty.mat"))["SMD"]
            @test saved["IndSMD"] isa AbstractArray{Any} && length(saved["IndSMD"]) == 2
            @test isempty(saved["IndSMD"][1]) && saved["IndSMD"][2] == 4.0
            # NDims 3 only when Z and Z_SE are both written, so the file loads in 3D
            s3 = smite_smd_3d(2)
            smld = quiet(() -> load_smite_2d(write_smd(dir, "zse.mat", s3)))
            smld.metadata["Z_SE"] = [0.1]                     # no longer one value per file row
            quiet(() -> save_smite(smld, dir, "zse-saved.mat"))
            saved = matread(joinpath(dir, "zse-saved.mat"))["SMD"]
            @test !haskey(saved, "Z_SE") && saved["NDims"] == 2
            # A complex Z_SE in one row (SMITE's fit can give one), loaded in 2D and saved, is
            # written as a complex column with NDims 3; load_smite_3d drops that row, as it does
            # in the original file
            s3 = smite_smd_3d(3); s3["Z_SE"] = col(ComplexF64[0.04, 0.05 + 0.01im, 0.04])
            smld = quiet(() -> load_smite_2d(write_smd(dir, "zsec.mat", s3)))
            save_smite(smld, dir, "zsec-saved.mat")
            saved = matread(joinpath(dir, "zsec-saved.mat"))["SMD"]
            @test saved["NDims"] == 3 && saved["Z_SE"] isa AbstractArray{ComplexF64}
            @test [e.id for e in quiet(() -> load_smite_3d(SmiteSMD(dir, "zsec-saved.mat"))).emitters] == [1, 3]
            # Z or Z_SE holding a value that is not a single or double is an error naming the
            # field and the file row, and nothing is written
            s3 = smite_smd_3d(2); s3["Z"] = Any[0.5, "bad"]
            smld = quiet(() -> load_smite_2d(write_smd(dir, "zbad.mat", s3)))
            @test_throws r"metadata Z of file row 2 is \"bad\".*remove it from the metadata" save_smite(
                smld, dir, "zbad-saved.mat")
            @test !isfile(joinpath(dir, "zbad-saved.mat"))
            # SMITE writes NDims 2 for its 3D fits too (FindROI sets it; the fit adds Z and Z_SE):
            # the file's populated Z makes a save 3D, with or without localizations
            s3 = smite_smd_3d(2); s3["NDims"] = 2.0
            smld = @test_logs (:warn, r"Z for each localization") load_smite_2d(write_smd(dir, "xyznb.mat", s3))
            for keep in ([1], Int[])
                sel = SmiteSMLD{Float64,eltype(smld.emitters)}(smld.emitters[keep], smld.camera,
                                                                smld.n_frames, smld.n_datasets, smld.metadata)
                save_smite(sel, dir, "xyznb-saved.mat")
                @test matread(joinpath(dir, "xyznb-saved.mat"))["SMD"]["NDims"] == 3
            end
            # A selection of no localizations from a 3D file loaded in 2D stays 3D
            smld = quiet(() -> load_smite_2d(write_smd(dir, "z3e.mat", smite_smd_3d(2))))
            none = SmiteSMLD{Float64,eltype(smld.emitters)}(smld.emitters[Int[]], smld.camera,
                                                             smld.n_frames, smld.n_datasets, smld.metadata)
            save_smite(none, dir, "z3e-saved.mat")
            @test matread(joinpath(dir, "z3e-saved.mat"))["SMD"]["NDims"] == 3
            # Z a double would round is an error naming the field and the file row
            s3 = smite_smd_3d(2); s3["Z"] = Any[Int64(2)^53 + 1, 0.5f0]
            smld = quiet(() -> load_smite_2d(write_smd(dir, "zbig.mat", s3)))
            @test_throws r"Z of file row 1 is 9007199254740993" save_smite(smld, dir, "zbig-saved.mat")
            @test !isfile(joinpath(dir, "zbig-saved.mat"))
            # A cell holding anything but numbers is an ArgumentError naming the field, required
            # or optional (an optional one used to fail later with a MethodError)
            for (key, v) in (("Photons", Any["a", "b"]), ("Y", Any[1.0, zeros(0, 0)]),
                             ("Bg_SE", Any["a", "b"]), ("ConnectID", Any[1.0, "x"]),
                             ("DatasetNum", Any[1.0, zeros(0, 0)]))
                s = smite_smd(2); s[key] = v
                @test_throws Regex("$key is not numeric") load_smite_2d(write_smd(dir, "cellbad_$key.mat", s))
            end
        end
    end

    @testset "3D without ZSize" begin
        # SMITE's createSMD defines XSize and YSize but no ZSize. This SMD is hand-built with
        # SMITE's fields.
        mktempdir() do dir
            s = smite_smd_3d(3)
            @test !haskey(s, "ZSize")
            smld = load_smite_3d(write_smd(dir, "nozsize.mat", s))
            @test length(smld.emitters) == 3
            @test [e.z for e in smld.emitters] ≈ vec(s["Z"])
            @test smld.metadata["data_size"] == [64, 64]
            s["ZSize"] = 7.0
            @test load_smite_3d(write_smd(dir, "zsize.mat", s)).metadata["data_size"] == [64, 64, 7]
        end
    end

    @testset "results without localizations" begin
        mktempdir() do dir
            # SMITE leaves XSize, YSize, NFrames, NDatasets and every column empty in a result
            # with no localizations: no camera can be built, and the error says so.
            s = smite_smd(1)
            for (k, v) in s
                (v isa Number || v isa AbstractArray) && k != "PixelSize" && (s[k] = zeros(0, 0))
            end
            @test_throws r"no image size \(XSize, YSize absent or empty; 0 localizations\)" load_smite_2d(write_smd(dir, "empty.mat", s))
            # No localizations but an image size: an empty data set with its camera.
            s = smite_smd(1)
            for k in ("X", "Y", "X_SE", "Y_SE", "Photons", "Bg", "Photons_SE", "Bg_SE", "FrameNum",
                      "DatasetNum", "ConnectID", "PValue", "ThreshFlag")
                s[k] = zeros(0, 0)
            end
            smld = load_smite_2d(write_smd(dir, "none.mat", s))
            @test isempty(smld.emitters)
            @test length(smld.camera.pixel_edges_x) == 65
            # No NFrames: an error that names it.
            s = smite_smd(2); delete!(s, "NFrames")
            @test_throws r"no NFrames or NDatasets" load_smite_2d(write_smd(dir, "nonframes.mat", s))
        end
    end

    @testset "complex values" begin
        mktempdir() do dir
            # A localization with a non-zero imaginary part in a position, photon or background
            # field is dropped with a warning; a zero imaginary part loads as its real part.
            s = smite_smd(5)
            s["X"] = col(ComplexF32[10, 17.5, 25 + 0im, 32.5, 40])
            s["Photons_SE"] = col(ComplexF32[30, 30, 30 + 2im, 30, 30])
            s["Bg"] = col(ComplexF32[5, 5, 5, 5, 5 - 1im])
            smd = write_smd(dir, "complex.mat", s)
            @test_logs (:warn, r"Found 2 emitters with non-zero imaginary") load_smite_2d(smd)
            smld = quiet(() -> load_smite_2d(smd))
            @test [e.id for e in smld.emitters] == [1, 2, 4]
            @test [e.x for e in smld.emitters] ≈ (Float64[10, 17.5, 32.5] .- 1) .* 0.1
            @test smld.metadata["complex_fields_removed"] == true
            @test sort(smld.metadata["complex_fields"]) == ["Bg", "Photons_SE"]
            @test (smld.metadata["original_emitter_count"], smld.metadata["removed_emitter_count"]) == (5, 2)
            # Complex values in a field loaded as its default (one per dataset) drop nothing.
            s = smite_smd(3); s["NDatasets"] = 2.0
            s["Bg_SE"] = col(ComplexF32[0.5 + 1im, 0.5])
            smld = quiet(() -> load_smite_2d(write_smd(dir, "complexdefault.mat", s)))
            @test length(smld.emitters) == 3
            @test !haskey(smld.metadata, "complex_fields_removed")
            # Row vectors: the dropped localization is the right one.
            s = smite_smd(4)
            s["Y"] = col(ComplexF32[5, 20, 35 + 1im, 50])
            for (k, v) in s
                v isa AbstractMatrix && size(v, 2) == 1 && size(v, 1) == 4 && (s[k] = permutedims(v))
            end
            smld = quiet(() -> load_smite_2d(write_smd(dir, "complexrows.mat", s)))
            @test [e.id for e in smld.emitters] == [1, 2, 4]
        end
    end

    @testset "row vectors and a single localization" begin
        mktempdir() do dir
            # Real files store columns; an SMD assembled in MATLAB may hold rows.
            s = smite_smd(4)
            for (k, v) in s
                v isa AbstractMatrix && size(v, 2) == 1 && size(v, 1) == 4 && (s[k] = permutedims(v))
            end
            smld = load_smite_2d(write_smd(dir, "rows.mat", s))
            @test length(smld.emitters) == 4
            @test [e.frame for e in smld.emitters] == 1:4
            # One localization: MAT reads each column as a scalar.
            smld = load_smite_2d(write_smd(dir, "one.mat", smite_smd(1)))
            @test length(smld.emitters) == 1
            @test smld.emitters[1].x ≈ (10 - 1) * 0.1
        end
    end

    @testset "save_smite writes SMITE pixels" begin
        mktempdir() do dir
            # Microns in, pixels out: the center of the camera's first pixel is SMITE's (1.5, 1.5).
            px = 0.108
            cam = IdealCamera(1:64, 1:64, px)
            es = [Emitter2DFit{Float64}(0.5px, 0.5px, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5),
                  Emitter2DFit{Float64}(3.0, 4.0, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5)]
            smld = SmiteSMLD{Float64,Emitter2DFit{Float64}}(es, cam, 1, 1, Dict{String,Any}())
            save_smite(smld, dir, "out.mat")
            out = matread(joinpath(dir, "out.mat"))["SMD"]
            @test vec(out["X"]) ≈ [1.5, 3.0 / px + 1]
            @test vec(out["Y"]) ≈ [1.5, 4.0 / px + 1]
            @test vec(out["X_SE"]) ≈ [0.02, 0.02] ./ px
            @test vec(out["Y_SE"]) ≈ [0.03, 0.03] ./ px
            # A SMITE file saved after loading holds its original pixel values.
            s = smite_smd(3; pixel_size=px)
            loaded = load_smite_2d(write_smd(dir, "in.mat", s))
            save_smite(loaded, dir, "again.mat")
            again = matread(joinpath(dir, "again.mat"))["SMD"]
            for k in ("X", "Y", "X_SE", "Y_SE")
                @test vec(again[k]) ≈ vec(s[k]) rtol = 1e-6
            end
        end
    end

    @testset "save_smite then load: the same data" begin
        # SMITE has no emitter id; the loaders number emitters by row, so `skip` drops `id` when the
        # data were not loaded from SMITE.
        same_emitters(a, b; skip=()) = length(a) == length(b) && all(zip(a, b)) do (p, q)
            all(f -> f in skip || isequal(getfield(p, f), getfield(q, f)) ||
                     (getfield(p, f) isa AbstractFloat && getfield(p, f) ≈ getfield(q, f)),
                fieldnames(typeof(p)))
        end
        mktempdir() do dir
            # load, save, load (2D, 3D without ZSize, a file with defaulted fields)
            s2 = smite_smd(4; pixel_size=0.108)
            s3 = smite_smd_3d(4; pixel_size=0.0978)
            sd = smite_smd(4); sd["ConnectID"] = zeros(UInt32, 0, 0); sd["Bg_SE"] = zeros(0, 0)
            for (name, s, load) in (("2d", s2, load_smite_2d), ("3d", s3, load_smite_3d), ("def", sd, load_smite_2d))
                a = load(write_smd(dir, "$name.mat", s))
                save_smite(a, dir, "$name-saved.mat")
                b = load(SmiteSMD(dir, "$name-saved.mat"))
                @test same_emitters(a.emitters, b.emitters)
                @test b.camera.pixel_edges_x ≈ a.camera.pixel_edges_x
                @test b.camera.pixel_edges_y ≈ a.camera.pixel_edges_y
                @test (b.n_frames, b.n_datasets) == (a.n_frames, a.n_datasets)
                saved = matread(joinpath(dir, "$name-saved.mat"))["SMD"]
                @test (saved["XSize"], saved["YSize"], saved["PixelSize"]) == (64, 64, s["PixelSize"])
                @test saved["NDims"] == (name == "3d" ? 3 : 2)
                @test !haskey(saved, "data_size") && !haskey(saved, "pixel_size")
                @test !haskey(saved, "smite_defaulted_fields")
                @test vec(saved["DriftX"]) == vec(s["DriftX"])   # other SMITE fields kept
            end
            # Any SMLD saves, not only a SmiteSMLD, and loads back.
            cam = IdealCamera(1:32, 1:16, 0.1)
            es = [Emitter2DFit{Float64}(1.0, 0.5, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5; frame=2, dataset=1),
                  Emitter2DFit{Float64}(2.5, 1.2, 900.0, 4.0, 0.02, 0.03, 30.0, 0.5; frame=7, dataset=1)]
            basic = BasicSMLD(es, cam, 10, 1, Dict{String,Any}())
            save_smite(basic, dir, "basic.mat")
            b = load_smite_2d(SmiteSMD(dir, "basic.mat"))
            @test same_emitters(es, b.emitters; skip=(:id,))
            @test [e.id for e in b.emitters] == [1, 2]
            @test b.camera.pixel_edges_x ≈ cam.pixel_edges_x
            @test b.camera.pixel_edges_y ≈ cam.pixel_edges_y
            # SMITE has one square pixel size: a camera with other pixels is an error.
            rect = BasicSMLD(es, IdealCamera(32, 16, (0.1, 0.2)), 10, 1, Dict{String,Any}())
            @test_throws r"one square pixel size" save_smite(rect, dir, "rect.mat")
        end
    end

    @testset "save_smite keeps SMITE's other fields with their localizations" begin
        mktempdir() do dir
            # Per-localization fields kept in metadata (PValue, LogLikelihood, ...) follow the
            # emitters through a filter and through complex screening, by the file row in `id`.
            s = smite_smd(5)
            s["PValue"] = col(Float32[0.1, 0.2, 0.3, 0.4, 0.5])
            s["LogLikelihood"] = col([-1.0, -2.0, -3.0, -4.0, -5.0])
            a = load_smite_2d(write_smd(dir, "a.mat", s))
            @test sort(a.metadata["smite_per_localization_fields"]) == ["LogLikelihood", "PValue", "ThreshFlag"]
            kept = SMLMCore.@filter(a, frame >= 3)        # rows 3, 4, 5
            save_smite(kept, dir, "kept.mat")
            k = matread(joinpath(dir, "kept.mat"))["SMD"]
            @test vec(k["PValue"]) == Float32[0.3, 0.4, 0.5]
            @test vec(k["LogLikelihood"]) == [-3.0, -4.0, -5.0]
            @test length(vec(k["ThreshFlag"])) == 3
            @test vec(k["X"]) ≈ vec(s["X"])[3:5]
            # Complex screening drops row 2; the saved fields drop it too.
            c = copy(s)
            c["X"] = col(ComplexF32[10, 17.5 + 1im, 25, 32.5, 40])
            b = quiet(() -> load_smite_2d(write_smd(dir, "complex.mat", c)))
            @test [e.id for e in b.emitters] == [1, 3, 4, 5]
            save_smite(b, dir, "screened.mat")
            sc = matread(joinpath(dir, "screened.mat"))["SMD"]
            @test vec(sc["PValue"]) == Float32[0.1, 0.3, 0.4, 0.5]
            # Subsets of one file concatenated: every emitter is still its row, so the fields follow.
            both = SMLMCore.cat_smld(a, kept)
            save_smite(both, dir, "both.mat")
            bo = matread(joinpath(dir, "both.mat"))["SMD"]
            @test vec(bo["PValue"]) == Float32[0.1, 0.2, 0.3, 0.4, 0.5, 0.3, 0.4, 0.5]
        end
    end

    @testset "save_smite drops SMITE's fields for emitters that are not their file rows" begin
        mktempdir() do dir
            s = smite_smd(6)
            s["Photons"] = col(Float32[1000, 1100, 1200, 1300, 1400, 1500])
            s["LogLikelihood"] = col([-1.0, -2.0, -3.0, -4.0, -5.0, -6.0])
            a = load_smite_2d(write_smd(dir, "a.mat", s))
            md = a.metadata
            notsaved(smld, name) = begin
                @test_logs (:warn, r"LogLikelihood.*not saved") match_mode = :any save_smite(smld, dir, name)
                out = matread(joinpath(dir, name))["SMD"]
                @test !haskey(out, "LogLikelihood") && !haskey(out, "PValue")
                out
            end
            E = Emitter2DFit{Float64}
            # Frame connection: each combined localization keeps its first member's id, with summed
            # photons; it is not that row, and SMITE's combined fields are not that row's.
            c = [E(e.x, e.y, 3e.photons, e.bg, e.σ_x, e.σ_y, e.σ_photons, e.σ_bg;
                   frame=e.frame, dataset=e.dataset, track_id=e.track_id, id=e.id) for e in a.emitters[[1, 4, 6]]]
            out = notsaved(SmiteSMLD{Float64,E}(c, a.camera, a.n_frames, a.n_datasets, copy(md)), "fc.mat")
            @test length(vec(out["X"])) == 3
            # Two files joined by hand with the first file's metadata: the second file's emitters
            # carry ids in range, but they are not the first file's rows.
            t = copy(s); t["Photons"] = col(Float32[2000, 2100, 2200, 2300, 2400, 2500])
            b = load_smite_2d(write_smd(dir, "b.mat", t))
            joined = vcat(filter(e -> e.frame <= 2, a.emitters), filter(e -> e.frame >= 3, b.emitters))
            notsaved(SmiteSMLD{Float64,E}(joined, a.camera, a.n_frames, a.n_datasets, copy(md)), "joined.mat")
            # Emitters built by hand (id 0) next to a loaded metadata dict.
            fresh = [E(1.0, 2.0, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5)]
            notsaved(SmiteSMLD{Float64,E}(fresh, a.camera, 1, 1, copy(md)), "fresh.mat")
            # Frames changed after loading (as merge_smld's frame adjustment does).
            shifted = [E(e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_photons, e.σ_bg;
                         frame=e.frame + 6, dataset=e.dataset, track_id=e.track_id, id=e.id) for e in a.emitters]
            notsaved(SmiteSMLD{Float64,E}(shifted, a.camera, 12, 1, copy(md)), "shifted.mat")
            # The loader's row record is two plain vectors (kept by any metadata checkpoint).
            @test md["smite_row_frames"] isa Vector{Int} && md["smite_row_photons"] isa Vector{Float64}
            # Without the row record nothing can be traced.
            norec = copy(md); delete!(norec, "smite_row_frames"); delete!(norec, "smite_row_photons")
            notsaved(SmiteSMLD{Float64,E}(a.emitters, a.camera, a.n_frames, a.n_datasets, norec), "norec.mat")
            # An emitter type whose id is not an integer cannot name a row.
            out = notsaved(BasicSMLD([StrId(e) for e in a.emitters], a.camera, a.n_frames, a.n_datasets, copy(md)), "strid.mat")
            @test length(vec(out["X"])) == 6
            # Nor can one with no id.
            out = notsaved(BasicSMLD([NoId(e) for e in a.emitters], a.camera, a.n_frames, a.n_datasets, copy(md)), "noid.mat")
            @test length(vec(out["X"])) == 6
            # A field replaced since loading, no longer one value per file row, is dropped alone,
            # with that reason; the other fields still follow their rows.
            kept = SMLMCore.@filter(a, frame >= 5)
            kept.metadata["LogLikelihood"] = [-50.0, -60.0]
            @test_logs (:warn, r"LogLikelihood no longer holds one value per file row") match_mode = :any save_smite(kept, dir, "replaced.mat")
            r = matread(joinpath(dir, "replaced.mat"))["SMD"]
            @test !haskey(r, "LogLikelihood")
            @test length(vec(r["PValue"])) == 2
            # A 2D file filtered to no localizations saves as 2D.
            none = SMLMCore.@filter(a, frame > 100)
            @test_logs save_smite(none, dir, "none.mat")      # nothing dropped, no warning
            nf = matread(joinpath(dir, "none.mat"))["SMD"]
            @test nf["NDims"] == 2
            @test haskey(nf, "Z") && isempty(nf["Z"])      # the 2D file's empty Z, as it was
        end
    end

    @testset "SMITE's own list of per-localization fields" begin
        mktempdir() do dir
            # Only the fields SMITE stacks per localization (catSMD's StackableFields) follow the
            # emitters; DriftX with as many frames as localizations, the loaders' own entries, or a
            # field SMITE does not stack are written as they were.
            s = smite_smd(4); s["NFrames"] = 4.0; s["DriftX"] = col(Float32[0.1, 0.2, 0.3, 0.4])
            s["Extra"] = col([1.0, 2.0, 3.0, 4.0]); s["PSFSigma"] = col(Float32[1.1, 1.2, 1.3, 1.4])
            a = load_smite_2d(write_smd(dir, "list.mat", s))
            @test sort(a.metadata["smite_per_localization_fields"]) == ["PSFSigma", "PValue", "ThreshFlag"]
            kept = SMLMCore.@filter(a, frame >= 3)
            save_smite(kept, dir, "listkept.mat")
            out = matread(joinpath(dir, "listkept.mat"))["SMD"]
            @test vec(out["PSFSigma"]) == Float32[1.3, 1.4]
            @test vec(out["DriftX"]) == Float32[0.1, 0.2, 0.3, 0.4]
            # All four saved: DriftX has as many values as localizations but is not a field SMITE
            # stacks per localization, so it is written, with no warning.
            @test_logs save_smite(a, dir, "listall.mat")
            @test vec(matread(joinpath(dir, "listall.mat"))["SMD"]["DriftX"]) == Float32[0.1, 0.2, 0.3, 0.4]
            # A single localization: SMITE's per-localization fields are scalars; nothing else is.
            one = load_smite_2d(write_smd(dir, "one.mat", smite_smd(1)))
            @test sort(one.metadata["smite_per_localization_fields"]) == ["PValue", "ThreshFlag"]
            # Older SMITE files hold some of these fields with one value per dataset. Saved with as
            # many localizations as values, such a field would load as one per localization: it is
            # dropped with a warning. With another count it is written as the file had it.
            s = smite_smd(5); s["NDatasets"] = 2.0; s["PValue"] = col(Float32[0.9, 0.8])
            a = load_smite_2d(write_smd(dir, "pd.mat", s))
            @test !("PValue" in a.metadata["smite_per_localization_fields"])
            two = SMLMCore.@filter(a, frame <= 2)
            @test_logs (:warn, r"PValue not saved: SMITE stores these per localization, they are not listed in smite_per_localization_fields") match_mode = :any save_smite(two, dir, "pd2.mat")
            @test !haskey(matread(joinpath(dir, "pd2.mat"))["SMD"], "PValue")
            # A stacked field added after loading, as many values as rows and saved localizations,
            # is dropped with the same (true) reason; listed, it is saved by row.
            b = load_smite_2d(write_smd(dir, "pd5.mat", smite_smd(5)))
            b.metadata["PSFSigma"] = [1.1, 1.2, 1.3, 1.4, 1.5]
            @test_logs (:warn, r"PSFSigma not saved: .*not listed in smite_per_localization_fields") match_mode = :any save_smite(b, dir, "added.mat")
            push!(b.metadata["smite_per_localization_fields"], "PSFSigma")
            save_smite(SMLMCore.@filter(b, frame >= 4), dir, "listed.mat")
            @test vec(matread(joinpath(dir, "listed.mat"))["SMD"]["PSFSigma"]) == [1.4, 1.5]
            three = SMLMCore.@filter(a, frame <= 3)
            save_smite(three, dir, "pd3.mat")
            @test vec(matread(joinpath(dir, "pd3.mat"))["SMD"]["PValue"]) == Float32[0.9, 0.8]
            # Metadata a user set on data not loaded from SMITE is written as given; a SMITE
            # per-localization field with one value per emitter warns that its order is unchecked.
            es = [Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5),
                  Emitter2DFit{Float64}(2.0, 2.0, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5)]
            mine = BasicSMLD(es, IdealCamera(1:64, 1:64, 0.1), 1, 1, Dict{String,Any}("PValue" => [0.5, 0.6]))
            @test_logs (:warn, r"PValue written in the order given") save_smite(mine, dir, "mine.mat")
            @test vec(matread(joinpath(dir, "mine.mat"))["SMD"]["PValue"]) == [0.5, 0.6]
        end
    end

    @testset "save_smite says when the drift is not the saved data's" begin
        mktempdir() do dir
            a = load_smite_2d(write_smd(dir, "a.mat", merge(smite_smd(2),
                Dict("NFrames" => 5.0, "DriftX" => fill(0.1, 5, 1), "DriftY" => fill(0.2, 5, 1)))))
            @test_logs save_smite(a, dir, "same.mat")
            # Joined, the data have two datasets and the drift of the first file only
            joined = quiet(() -> SMLMCore.merge_smld(a, a; adjust_datasets=true))
            @test joined.n_datasets == 2
            said = r"DriftX \(5 × 1\), DriftY \(5 × 1\) written as loaded, but the data have 5 frames and 2 datasets"
            @test_logs (:warn, said) match_mode=:any save_smite(joined, dir, "joined.mat")
            # A frame count of 0 is unknown, so there is nothing to compare with
            unknown = SmiteSMLD{Float64,Emitter2DFit{Float64}}(a.emitters, a.camera, 0, 1, a.metadata)
            @test_logs save_smite(unknown, dir, "unknown.mat")
        end
    end

    @testset "save_smite skips the loaders' own metadata" begin
        mktempdir() do dir
            # Loading B must describe B, not the file B was saved from.
            c = smite_smd(3)
            c["X"] = col(ComplexF32[10, 25 + 1im, 40])
            a = quiet(() -> load_smite_2d(write_smd(dir, "A.mat", c)))
            @test a.metadata["complex_fields_removed"] == true
            save_smite(a, dir, "B.mat")
            saved = matread(joinpath(dir, "B.mat"))["SMD"]
            for k in ("original_file", "complex_fields_removed", "complex_fields", "original_emitter_count",
                      "removed_emitter_count", "smite_per_localization_fields")
                @test !haskey(saved, k)
            end
            b = load_smite_2d(SmiteSMD(dir, "B.mat"))
            @test b.metadata["original_file"] == "B.mat"
            @test !haskey(b.metadata, "complex_fields_removed")
            @test !occursin("Complex", sprint(show, MIME("text/plain"), b))
            # A file field that shares a loader key's name does not replace the loader's value.
            s = smite_smd(2); s["original_file"] = "elsewhere.mat"
            @test load_smite_2d(write_smd(dir, "C.mat", s)).metadata["original_file"] == "C.mat"
            # Nor does a file field named like an entry the loader sets only sometimes.
            s = smite_smd(2); s["complex_fields_removed"] = 1.0; s["smite_defaulted_fields"] = "ConnectID"
            d = load_smite_2d(write_smd(dir, "D.mat", s))
            @test !haskey(d.metadata, "complex_fields_removed")
            @test !haskey(d.metadata, "smite_defaulted_fields")
        end
    end

    @testset "save_smite writes empty defaulted fields back empty" begin
        mktempdir() do dir
            # SMITE treats an empty ConnectID (no frame connection) differently from zeros.
            s = smite_smd(3); s["ConnectID"] = zeros(UInt32, 0, 0)
            s["NDatasets"] = 2.0; s["Photons_SE"] = col(Float32[31, 32])
            a = quiet(() -> load_smite_2d(write_smd(dir, "a.mat", s)))
            save_smite(a, dir, "b.mat")
            saved = matread(joinpath(dir, "b.mat"))["SMD"]
            @test isempty(saved["ConnectID"])
            # MAT 0.10 and 0.11 read an empty MATLAB char field ('') as empty text: SMITE's own
            # fields become empty arrays as the file is read; any other field keeps its text, and
            # an empty-text ConnectID set by hand is written back empty
            a.metadata["ConnectID"] = ""
            save_smite(a, dir, "b-text.mat")
            @test isempty(matread(joinpath(dir, "b-text.mat"))["SMD"]["ConnectID"])
            md = SMLMio._smite_metadata(Dict{String,Any}("PixelSize" => "", "Comment" => "", "Z" => (1.0, 2.0),
                                                         "Extra" => Dict{String,Any}("t" => (3, 4))))
            @test md["PixelSize"] == zeros(0, 0) && md["Comment"] == "" && md["Z"] == [1.0, 2.0]
            @test md["Extra"]["t"] == [3, 4]
            @test SMLMio._smite_scalar("f", Dict{String,Any}("XSize" => zeros(0, 0)), "XSize") === nothing
            fields = Dict{String,Any}("PValue" => "", "Z" => "", "X" => "", "PixelSize" => "",
                                      "NFrames" => "", "Comment" => "", "Label" => "x")
            SMLMio._smite_empty_text!(fields)
            @test all(k -> fields[k] == zeros(0, 0), ("PValue", "Z", "X", "PixelSize", "NFrames"))
            @test fields["Comment"] == "" && fields["Label"] == "x"
            # End to end: a file without localizations whose fields are empty char fields loads
            # with no localizations and saves again (MAT 0.10 and 0.11 read them as empty text)
            s0 = smite_smd_3d(0)
            for k in ("X", "Y", "FrameNum", "Z", "Z_SE", "PValue", "ConnectID")
                s0[k] = ""
            end
            smld0 = load_smite_3d(write_smd(dir, "emptychar.mat", s0))
            @test isempty(smld0.emitters)
            save_smite(smld0, dir, "emptychar-saved.mat")
            @test isempty(load_smite_3d(SmiteSMD(dir, "emptychar-saved.mat")).emitters)
            # A per-dataset value is not one per localization: the saved column is the NaN that
            # loaded, never the per-dataset numbers, which a later load could take for
            # per-localization uncertainties.
            @test all(isnan, vec(saved["Photons_SE"])) && length(vec(saved["Photons_SE"])) == 3
            b = quiet(() -> load_smite_2d(SmiteSMD(dir, "b.mat")))
            @test all(e -> isnan(e.σ_photons), b.emitters)
            @test b.metadata["smite_defaulted_fields"] == ["ConnectID"]
            # Kept rows as many as the datasets: still NaN.
            two = SMLMCore.@filter(a, frame <= 2)
            save_smite(two, dir, "two.mat")
            t = quiet(() -> load_smite_2d(SmiteSMD(dir, "two.mat")))
            @test all(e -> isnan(e.σ_photons), t.emitters)
            # Values set since loading are written.
            a.emitters[1].track_id = 7
            save_smite(a, dir, "c.mat")
            @test vec(matread(joinpath(dir, "c.mat"))["SMD"]["ConnectID"]) == [7.0, 0.0, 0.0]
        end
    end

    @testset "save_smite cameras and number types" begin
        mktempdir() do dir
            # Float32 cameras, whose edges carry Float32 rounding, save and load back.
            e32 = [Emitter2DFit{Float32}(1.0f0, 2.0f0, 1000.0f0, 5.0f0, 0.02f0, 0.03f0, 30.0f0, 0.5f0),
                   Emitter2DFit{Float32}(40.0f0, 25.5f0, 900.0f0, 4.0f0, 0.02f0, 0.03f0, 30.0f0, 0.5f0)]
            for cam in (IdealCamera(1:512, 1:512, 0.1f0), SMLMCore.SCMOSCamera(256, 256, 0.1f0, 1.6f0))
                save_smite(BasicSMLD(e32, cam, 1, 1, Dict{String,Any}()), dir, "f32.mat")
                b = load_smite_2d(SmiteSMD(dir, "f32.mat"))
                @test [e.x for e in b.emitters] ≈ [1.0, 40.0] rtol = 1e-6
                @test [e.y for e in b.emitters] ≈ [2.0, 25.5] rtol = 1e-6
                @test length(b.camera.pixel_edges_x) == length(cam.pixel_edges_x)
            end
            # A Float32 camera (from a MATLAB single PixelSize) writes PixelSize as single and loads
            # back as the same Float32 camera, so the saved copy combines with the original
            orig = load_smite_2d(write_smd(dir, "px32src.mat", smite_smd(3; pixel_size=0.1f0)))
            @test orig.camera isa IdealCamera{Float32}
            save_smite(orig, dir, "f32cam.mat")
            @test matread(joinpath(dir, "f32cam.mat"))["SMD"]["PixelSize"] === 0.1f0
            back = load_smite_2d(SmiteSMD(dir, "f32cam.mat"))
            @test back.camera isa IdealCamera{Float32}
            @test back.camera.pixel_edges_x == orig.camera.pixel_edges_x
            @test length(SMLMCore.cat_smld(orig, back).emitters) == 6
            @test length(SMLMCore.merge_smld(orig, back).emitters) == 6
            # Float32 emitters keep Float32 position columns (MATLAB single), as before.
            saved = matread(joinpath(dir, "f32.mat"))["SMD"]
            @test eltype(saved["X"]) == Float32 && eltype(saved["X_SE"]) == Float32
            # The saved PixelSize is the camera's pixel, not a rounded mean over its width.
            e64 = [Emitter2DFit{Float64}(1.0, 2.0, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5)]
            save_smite(BasicSMLD(e64, IdealCamera(1:200, 1:200, 0.0954), 1, 1, Dict{String,Any}()), dir, "px.mat")
            saved = matread(joinpath(dir, "px.mat"))["SMD"]
            @test saved["PixelSize"] === 0.0954
            # Counts and indices are doubles, as SMITE writes them.
            @test all(k -> saved[k] isa Float64, ("XSize", "YSize", "NDims", "NFrames", "NDatasets"))
            @test all(k -> eltype(saved[k]) == Float64, ("FrameNum", "DatasetNum", "ConnectID"))
            # SMITE has no origin: a camera whose first edge is not at 0 warns, and the file loads
            # back with the camera at 0 and the positions moved with it.
            off = IdealCamera(collect(1.0:0.1:7.4), collect(2.0:0.1:8.4))
            e = [Emitter2DFit{Float64}(1.05, 2.25, 1000.0, 5.0, 0.02, 0.03, 30.0, 0.5)]
            @test_logs (:warn, r"first pixel edge is at \(1.0, 2.0\)") save_smite(BasicSMLD(e, off, 1, 1, Dict{String,Any}()), dir, "off.mat")
            b = load_smite_2d(SmiteSMD(dir, "off.mat"))
            @test b.emitters[1].x ≈ 0.05 && b.emitters[1].y ≈ 0.25
            @test b.camera.pixel_edges_x[1] == 0
        end
    end
end

@testset "the mean photons shown are right for large tables and narrow floats" begin
    # Summed in the emitters' type, the first shows 1007.8, the second 1234.6 and the Float16 one Inf
    shown(smld) = match(r"Mean photons: (.*)", sprint(show, MIME("text/plain"), smld))[1]
    cam = IdealCamera(1:64, 1:64, 0.1)
    function table(T, photons, n)
        e = Emitter2DFit{T}(T.((1, 1, photons, 5, 0.02, 0.02, 30, 0.5))...)
        return SmiteSMLD{Float64,typeof(e)}(fill(e, n), cam, 1, 1, Dict{String,Any}())
    end
    for (T, n, photons) in ((Float32, 10^6, 1000), (Float32, 10^6, 1234.5), (Float16, 100, 1000),
                            (Float64, 10, 1000), (BigFloat, 3, 1000))
        @test shown(table(T, photons, n)) == string(float(photons))
    end
    @test shown(table(Float32, 1000, 0)) == "N/A"
end

@testset "loader errors name what is wrong" begin
    mktempdir() do dir
        # FrameNum, DatasetNum and ConnectID become Int: an ArgumentError naming the field, not an InexactError
        for (key, bad, what) in (("FrameNum", [1.0, 2.5, 3.0], "2.5"),
                                 ("DatasetNum", [1.0, 1.0, NaN], "NaN"),
                                 ("ConnectID", [0.0, Inf, 2.0], "Inf"),
                                 ("FrameNum", ComplexF64[1, 2 + 1im, 3], "2.0 + 1.0im"))
            s = smite_smd(3); s[key] = col(bad)
            smd = write_smd(dir, "int_$key.mat", s)
            for load in (load_smite_2d, load_smite_3d)
                s3 = load === load_smite_3d ? smite_smd_3d(3) : s
                load === load_smite_3d && (s3[key] = col(bad); smd = write_smd(dir, "int3_$key.mat", s3))
                err = try load(smd); nothing catch ex; ex end
                @test err isa ArgumentError
                @test occursin("$key must hold whole numbers", err.msg)
                @test occursin(what, err.msg)
            end
        end
        # A complex field with a zero imaginary part is its real part, as in the screening of the other fields
        s = smite_smd(3); s["FrameNum"] = col(ComplexF64[1, 2, 3])
        @test [e.frame for e in load_smite_2d(write_smd(dir, "intc.mat", s)).emitters] == [1, 2, 3]

        # NFrames or NDatasets with one value per dataset: the error says what the file holds
        s = smite_smd(3); s["NFrames"] = col([100.0, 80.0]); s["NDatasets"] = 2.0
        err = try load_smite_2d(write_smd(dir, "perds.mat", s)); nothing catch ex; ex end
        @test err isa ArgumentError
        @test occursin("NFrames holds 2 values", err.msg)
        @test !occursin("no NFrames or NDatasets", err.msg)
        s = smite_smd(3); s["NDatasets"] = reshape([2.0, 2.0], 1, 2)
        @test_throws r"NDatasets holds 2 values" load_smite_2d(write_smd(dir, "perds2.mat", s))

        # Sizes and counts that are not whole numbers: an ArgumentError naming the field
        for (key, v) in (("XSize", 64.5), ("YSize", NaN), ("NFrames", 99.5), ("NDatasets", 1.5))
            s = smite_smd(3); s[key] = v
            @test_throws Regex("$key must be a whole number") load_smite_2d(write_smd(dir, "size_$key.mat", s))
        end
        # ZSize, which SMITE does not write, is never an error: one that is not a whole number
        # stays in the metadata only (0.1.0 refused the file)
        s = smite_smd_3d(3); s["ZSize"] = 7.5
        smld = load_smite_3d(write_smd(dir, "size_ZSize.mat", s))
        @test smld.metadata["data_size"] == [64, 64] && smld.metadata["ZSize"] == 7.5

        # DatasetNum and ConnectID are checked on the loaded rows only: a row dropped by the
        # complex screening may hold anything, as before
        s = smite_smd(3)
        s["X"] = col(ComplexF32[10, 20 + 1im, 30])
        s["DatasetNum"] = col([1.0, 1.5, 1.0]); s["ConnectID"] = col([0.0, NaN, 2.0])
        smld = quiet(() -> load_smite_2d(write_smd(dir, "dropped.mat", s)))
        @test [e.id for e in smld.emitters] == [1, 3]
        @test [e.track_id for e in smld.emitters] == [0, 2]
    end
end

@testset "scalar fields are checked as stored, before conversion" begin
    mktempdir() do dir
        ld(name, s; kw...) = load_smite_2d(write_smd(dir, name, s); kw...)
        # The camera keeps the pixel size's floating-point type, as SMLMData 0.7.1 did
        s = smite_smd(3; pixel_size=0.125f0)
        smld = ld("px32type.mat", s)
        @test smld.camera isa IdealCamera{Float32}
        @test smld.metadata["pixel_size"] === 0.125f0
        @test [e.x for e in smld.emitters] == (Float64.(vec(s["X"])) .- 1) .* 0.125
        @test smld.emitters[1] isa Emitter2DFit{Float64}
        @test ld("px64type.mat", smite_smd(3)).camera isa IdealCamera{Float64}
        nopx = smite_smd(3); delete!(nopx, "PixelSize")
        @test ld("pxkw32.mat", nopx; pixel_size=0.1f0).camera isa IdealCamera{Float32}
        @test ld("pxkw64.mat", nopx; pixel_size=0.1).camera isa IdealCamera{Float64}
        # Every other real number becomes a Float64 (MATLAB has single and double only), so the
        # positions are computed in Float64 whatever the pixel size's type; a complex value with
        # no imaginary part is its real part
        for kw in (big"0.125", Float16(0.125), 1 // 8)
            smld = ld("pxkw_$(typeof(kw)).mat", nopx; pixel_size=kw)
            @test smld.camera isa IdealCamera{Float64}
            @test smld.metadata["pixel_size"] === 0.125
            @test [e.x for e in smld.emitters] == (Float64.(vec(nopx["X"])) .- 1) .* 0.125
        end
        @test ld("pxint.mat", smite_smd(3; pixel_size=1)).metadata["pixel_size"] === 1.0
        @test ld("pxc0.mat", smite_smd(3; pixel_size=ComplexF64(0.1, 0))).metadata["pixel_size"] === 0.1
        s = smite_smd(3); s["NFrames"] = ComplexF64(100, 0)
        @test ld("nfc0.mat", s).n_frames == 100

        # Counts and frames load exactly, with no rounding through Float64 (an Int must hold them)
        if Sys.WORD_SIZE == 64
            big = Int64(2)^53 + 1
            s = smite_smd(3); s["NFrames"] = big; s["FrameNum"] = col(Int64[1, 2, big])
            smld = ld("big.mat", s)
            @test smld.n_frames == big
            @test smld.emitters[3].frame == big
            @test smld.metadata["smite_row_frames"][3] == big
        end

        # NFrames 0 ("unknown" in the lab's packages) and NDatasets 0 load, as in 0.1.0
        s = smite_smd(3); s["NFrames"] = 0.0; s["NDatasets"] = 0.0
        smld = ld("zero_counts.mat", s)
        @test smld.n_frames == 0 && smld.n_datasets == 0

        # A complex value, a value that is not a number, several values, an image size below 1,
        # a count below 0, or a pixel size that is not finite: an ArgumentError naming the field
        for (key, v, msg) in (("NFrames", 1.0 + 2.0im, "NFrames must be a whole number of at least 0"),
                              ("NDatasets", 1.0 + 1.0im, "NDatasets must be a whole number"),
                              ("XSize", 64.0 + 0.5im, "XSize must be a whole number"),
                              ("PixelSize", 0.1 + 0.2im, "PixelSize 0.1 + 0.2im is not a real number"),
                              ("XSize", "64", "XSize is not a number"),
                              ("PixelSize", "0.1", "PixelSize is not a number"),
                              ("NFrames", Any["100"], "NFrames is not a number"),
                              ("PixelSize", col([0.1, 0.1]), "PixelSize holds 2 values; SMLMio loads files with one PixelSize (SMITE's catSMD"),
                              ("YSize", col([64.0, 64.0]), "YSize holds 2 values"),
                              ("XSize", 0.0, "XSize must be a whole number of at least 1, but is 0.0"),
                              ("YSize", -3.0, "YSize must be a whole number of at least 1"),
                              ("NFrames", -1.0, "NFrames must be a whole number of at least 0"),
                              ("NDatasets", -1.0, "NDatasets must be a whole number of at least 0"),
                              ("XSize", 1e300, "XSize must be a whole number"),
                              ("PixelSize", Inf, "PixelSize Inf is not finite"),
                              ("PixelSize", NaN, "PixelSize NaN is not finite"))
            s = smite_smd(3); s[key] = v
            err = try ld("bad_$key.mat", s); nothing catch ex; ex end
            @test err isa ArgumentError
            err isa ArgumentError && @test occursin(msg, err.msg)
        end
        # A whole number too large for an Int in a per-localization field names it, not an InexactError
        s = smite_smd(3); s["FrameNum"] = col([1.0, 1e300, 3.0])
        @test_throws r"FrameNum must hold whole numbers an Int holds, but row 2" ld("frame_huge.mat", s)
        # The pixel_size keyword is checked the same way
        @test_throws r"pixel_size is not a number" ld("pxkwtext.mat", nopx; pixel_size="0.1")
        @test_throws r"pixel_size Inf is not finite" ld("pxkwinf.mat", nopx; pixel_size=Inf)
        # A Float32 pixel size whose camera edges overflow, or round onto each other, is an error
        s = smite_smd(3; pixel_size=floatmax(Float32)); s["XSize"] = 2.0
        @test_throws r"do not give finite, increasing pixel edges in Float32" ld("pxhuge.mat", s)
        s = smite_smd(3; pixel_size=1.0f0); s["XSize"] = Float64(2^24 + 1); s["YSize"] = 1.0
        @test_throws r"16777217 × 1 pixels of 1.0 µm do not give finite, increasing" ld("pxwide.mat", s)
        s["PixelSize"] = 1.0                       # in Float64 the same image is fine
        @test length(ld("pxwide64.mat", s).camera.pixel_edges_x) == 2^24 + 2
        # ZSize, which SMITE does not write: in 3D a ZSize that is one whole number of at least 0
        # is appended to data_size; every ZSize stays in the metadata (0.1.0's 3D loader dropped
        # one of several values or text, and refused one that was not whole)
        ld3(name, s) = load_smite_3d(write_smd(dir, name, s))
        s3 = smite_smd_3d(3); s3["ZSize"] = 0.0
        @test ld3("zs0.mat", s3).metadata["data_size"] == [64, 64, 0]
        s3 = smite_smd_3d(3); s3["ZSize"] = 11.0
        smld = ld3("zs11.mat", s3)
        @test smld.metadata["data_size"] == [64, 64, 11] && smld.metadata["ZSize"] == 11
        for v in (col([5.0, 6.0]), "text", -2.0, 2.5, 3.0 + 1.0im)
            s3 = smite_smd_3d(3); s3["ZSize"] = v
            smld = ld3("zsodd.mat", s3)
            @test smld.metadata["data_size"] == [64, 64] && smld.metadata["ZSize"] == v
        end
        s = smite_smd(3); s["ZSize"] = "not read in 2D"
        @test ld("zs2d.mat", s).metadata["ZSize"] == "not read in 2D"
        # So any ZSize save_smite writes back loads: a native 3D SMLD's metadata ZSize of -1
        e3 = Emitter3DFit{Float64}(1.0, 1.5, 0.5, 1000.0, 10.0, 0.01, 0.01, 0.125, 50.0, 2.0)
        save_smite(BasicSMLD([e3], IdealCamera(1:64, 1:64, 0.1), 1, 1, Dict{String,Any}("ZSize" => -1.0)),
                   dir, "zsneg-saved.mat")
        smld = load_smite_3d(SmiteSMD(dir, "zsneg-saved.mat"))
        @test smld.metadata["data_size"] == [64, 64] && smld.metadata["ZSize"] == -1
        # A 3D round trip keeps ZSize
        s3 = smite_smd_3d(3); s3["ZSize"] = 11.0
        save_smite(ld3("zsrt.mat", s3), dir, "zsrt-saved.mat")
        @test load_smite_3d(SmiteSMD(dir, "zsrt-saved.mat")).metadata["data_size"] == [64, 64, 11]
    end
end
