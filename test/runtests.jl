using Aqua
using PSRFITSFiles
using Test
using TimeDomainRadioData

include("common.jl")

f64s(x) = describe(Float64.(vec(x)), reverse(size(x)))

# The record of a PSRFITS file, as the Rust priwo writes it.
function record(path)
    meta, data = loadpsrfits(path)
    r = Dict{String, Any}(
        "hdus" => [PSRFITSFiles.extname(h) === nothing ? nothing : String(PSRFITSFiles.extname(h)) for h in meta[:hdus]],
        "obs_mode" => meta[:obs_mode], "telescope" => meta[:telescope], "src_name" => meta[:src_name],
        "stt_imjd" => meta[:stt_imjd], "stt_smjd" => Float64(meta[:stt_smjd]),
        "stt_offs" => Float64(meta[:stt_offs]),
        "nsub" => meta[:nsub], "npol" => meta[:npol], "nchan" => meta[:nchan],
        "nbits" => meta[:nbits], "tbin" => Float64(meta[:tbin]),
        "tsubint" => describe(meta[:tsubint], (meta[:nsub],)),
        "offs_sub" => describe(meta[:offs_sub], (meta[:nsub],)),
        "dat_freq" => f64s(meta[:dat_freq]), "dat_wts" => f64s(meta[:dat_wts]),
        "dat_offs" => f64s(meta[:dat_offs]), "dat_scl" => f64s(meta[:dat_scl]),
    )
    if PSRFITSFiles.issearch(meta)
        r["nsblk"] = meta[:nsblk]
        r["data"] = describe(vec(data), (meta[:nsub], meta[:nsblk], meta[:npol], meta[:nchan]))
    else
        r["nbin"] = meta[:nbin]
        r["data"] = describe(vec(data), reverse(size(data)))
    end
    return r
end

rewrite(path, out) = savepsrfits(out, loadpsrfits(path)...)

const SEARCH = "parkes_4bit.sf"
const FOLD = "B1855+09.L-wide.PUPPI.11y.x.sum.sm"

@testset "PSRFITSFiles.jl" begin
    @testset "Conformance: $name" for name in datafiles(("psrfits.search", "psrfits.fold"))
        ok, identical = conforms(name, record, rewrite)
        @test ok
        @test identical
    end

    mktempdir() do dir
        @testset "Search mode" begin
            meta, data = loadpsrfits(datafile(SEARCH))
            @test size(data) == (416, 4, 4096) && eltype(data) == UInt8
            @test (meta[:nbits], meta[:tbin]) == (4, 0.000512)
            # Edited samples are written, and the rest of the file is kept.
            edited = copy(data)
            edited[1, 1, 1] = 15 - edited[1, 1, 1]
            out = joinpath(dir, "edited.sf")
            savepsrfits(out, meta, edited)
            @test last(loadpsrfits(out)) == edited
            a, b = read(out), read(datafile(SEARCH))
            @test length(a) == length(b) && count(a .!= b) == 1
            # Values that do not fit, or the wrong size, leave no file.
            bad = copy(data)
            bad[1] = 16
            @test_throws InexactError savepsrfits(joinpath(dir, "bad.sf"), meta, bad)
            @test_throws DimensionMismatch savepsrfits(joinpath(dir, "bad.sf"), meta, data[:, :, 1:10])
            @test !isfile(joinpath(dir, "bad.sf"))
            @test_throws ArgumentError loadpsrfits(DynamicSpectrum, datafile(SEARCH))
            # A directory is not replaced, and a file keeps its mode.
            @test_throws ArgumentError savepsrfits(mkdir(joinpath(dir, "sub")), meta, data)
            @test isdir(joinpath(dir, "sub"))
            if !Sys.iswindows()
                chmod(out, 0o640)
                savepsrfits(out, meta, data)
                @test filemode(out) & 0o777 == 0o640
            end
        end

        @testset "Fold mode" begin
            meta, data = loadpsrfits(datafile(FOLD))
            @test size(data) == (2048, 1, 1, 1) && eltype(data) == Int16
            @test extrema(data) == (-16383, 16383)
            _, scaled = loadpsrfits(datafile(FOLD); scaled = true)
            @test scaled ≈ data .* meta[:dat_scl][1] .+ meta[:dat_offs][1]
            cube = loadpsrfits(FoldedCube, datafile(FOLD))
            @test size(cube) == (2048, 1, 1)
            @test ephemeris(cube).epoch == 56374.4375
            @test dm(cube) == 13.299393
            @test source(cube) == "B1855+09"
            @test_throws ArgumentError loadpsrfits(FoldedCube, datafile(SEARCH))
        end
    end

    @testset "Aqua" begin
        Aqua.test_all(PSRFITSFiles)
    end
end
