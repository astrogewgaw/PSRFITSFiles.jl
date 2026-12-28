module PSRFITSFiles

using FITSFiles: FITSFiles, HDU, fits
using Logging: Logging, ConsoleLogger, with_logger
using OrderedCollections: OrderedDict
using PackedIntegers: pack, unpack
using TimeDomainRadioData:
    DynamicSpectrum, FoldEphemeris, FoldedCube, ObservationInfo, info

export loadpsrfits
export savepsrfits

# FITSFiles warns about everything in a file that the FITS standard does not
# allow, which in PSRFITS includes its unit strings ("RAD", "CM-3"). Only
# errors are shown while a file is read or rebuilt.
quietly(f) = with_logger(f, ConsoleLogger(stderr, Logging.Error))

# Write the file at `path` with `f(tmp)`, atomically: to a temporary file next
# to it, renamed over `path` once complete. On any error, nothing is left. A
# link is followed, and an existing file must be writable, and keeps its mode.
function atomically(f, path::AbstractString)
    ispath(path) && !isfile(path) && throw(ArgumentError("`$path` is not a file"))
    exists = isfile(path)
    # A rename would replace even a file that may not be written.
    exists && close(open(path, "r+"))
    target = path
    for _ in 1:40  # As in Linux; ends a loop of links.
        islink(target) || break
        target = joinpath(dirname(target), readlink(target))
    end
    tmp = tempname(dirname(abspath(target)); cleanup = false)
    try
        f(tmp)
        # FITSFiles makes the file anew, so its mode is set last.
        exists && chmod(tmp, filemode(path) & 0o7777)
        # Not `mv`, which first deletes what is there, even a directory.
        Base.Filesystem.rename(tmp, target)
    catch
        rm(tmp; force = true)
        rethrow()
    end
    return nothing
end

extname(h) = (i = findfirst(c -> c.key == "EXTNAME", h.cards); i === nothing ? nothing : strip(string(h.cards[i].value)))

function cardvalue(h, key, default = nothing)
    i = findfirst(c -> c.key == key, h.cards)
    i === nothing && return default
    v = h.cards[i].value
    return v isa AbstractString ? String(strip(v)) : v
end

function hdu(hdus, name)
    i = findfirst(h -> extname(h) == name, hdus)
    i === nothing && throw(ArgumentError("no $name HDU"))
    return i
end

issearch(meta) = meta[:obs_mode] ∈ ("SEARCH", "SRCH")

# A table column in file order: FITSFiles puts the row first.
fileorder(col::AbstractVector) = col
fileorder(col::AbstractArray) = vec(permutedims(col, (2:ndims(col)..., 1)))

# A column with one row per sub-integration, as `width × nsub` (column-major,
# so each column of the result is a row of the table).
percolumn(col, width, nsub) = reshape(Float64.(fileorder(col)), width, nsub)

"""
    loadpsrfits(f; scaled = false)

Load a PSRFITS search-mode or fold-mode file: an `OrderedDict` of its header
values and columns, and its data.

Search-mode data are an `nchan × npol × nsamples` array (`nsamples = nsblk ×
nsub`) of the stored samples: 1, 2 and 4-bit samples are unpacked to `UInt8`.
Fold-mode data are an `nbin × nchan × npol × nsub` array of the stored
`Int16`s, or, with `scaled = true`, of `Float32`s in physical units
(`data × DAT_SCL + DAT_OFFS`).

`meta[:hdus]` holds every HDU of the file, so that [`savepsrfits`](@ref)
writes it back byte for byte. The other keys are read from it: `:obs_mode`,
`:telescope`, `:src_name`, `:stt_imjd`, `:stt_smjd`, `:stt_offs`, `:nsub`,
`:npol`, `:nchan`, `:nbits`, `:tbin`, `:nsblk` or `:nbin`, `:tsubint`,
`:offs_sub`, and `:dat_freq`, `:dat_wts` (`nchan × nsub`), `:dat_offs` and
`:dat_scl` (`npol·nchan × nsub`).
"""
function loadpsrfits(f::AbstractString; scaled = false)
    # Units are kept as text, so that every card is written back as read.
    hdus = quietly(() -> fits(f; units = false))
    primary = hdus[1]
    sub = hdus[hdu(hdus, "SUBINT")]
    meta = OrderedDict{Symbol, Any}(:hdus => hdus)
    meta[:obs_mode] = cardvalue(primary, "OBS_MODE", "")
    meta[:telescope] = cardvalue(primary, "TELESCOP")
    meta[:src_name] = cardvalue(primary, "SRC_NAME")
    meta[:stt_imjd] = cardvalue(primary, "STT_IMJD")
    meta[:stt_smjd] = cardvalue(primary, "STT_SMJD")
    meta[:stt_offs] = cardvalue(primary, "STT_OFFS")
    cols = sub.data
    nsub = length(cols.TSUBINT)
    npol = Int(cardvalue(sub, "NPOL"))
    nchan = Int(cardvalue(sub, "NCHAN"))
    meta[:nsub], meta[:npol], meta[:nchan] = nsub, npol, nchan
    meta[:nbits] = cardvalue(sub, "NBITS")
    meta[:tbin] = cardvalue(sub, "TBIN")
    meta[:tsubint] = Float64.(cols.TSUBINT)
    meta[:offs_sub] = Float64.(cols.OFFS_SUB)
    meta[:dat_freq] = percolumn(cols.DAT_FREQ, nchan, nsub)
    meta[:dat_wts] = percolumn(cols.DAT_WTS, nchan, nsub)
    meta[:dat_offs] = percolumn(cols.DAT_OFFS, npol * nchan, nsub)
    meta[:dat_scl] = percolumn(cols.DAT_SCL, npol * nchan, nsub)
    raw = fileorder(cols.DATA)
    if issearch(meta)
        nsblk = Int(cardvalue(sub, "NSBLK"))
        meta[:nsblk] = nsblk
        nbits = Int(meta[:nbits])
        # PSRFITS puts the first sample of a byte in its most significant bits.
        samples = nbits ∈ (1, 2, 4) ? unpack(raw; n = nbits, bitorder = :msb) : raw
        length(samples) == nchan * npol * nsblk * nsub ||
            throw(DimensionMismatch("DATA does not match NSBLK, NPOL and NCHAN"))
        return meta, reshape(samples, nchan, npol, nsblk * nsub)
    end
    nbin = Int(cardvalue(sub, "NBIN"))
    meta[:nbin] = nbin
    length(raw) == nbin * nchan * npol * nsub ||
        throw(DimensionMismatch("DATA does not match NBIN, NCHAN and NPOL"))
    data = reshape(raw, nbin, nchan, npol, nsub)
    scaled || return meta, data
    scl = reshape(meta[:dat_scl], 1, nchan, npol, nsub)
    offs = reshape(meta[:dat_offs], 1, nchan, npol, nsub)
    return meta, Float32.(data .* scl .+ offs)
end

"""
    savepsrfits(f, meta, data)

Save a PSRFITS file loaded with [`loadpsrfits`](@ref), with its data replaced
by `data`: stored samples (not scaled), of the file's type and shape. Every
other byte is written as it was read. The file is written atomically.
"""
function savepsrfits(f::AbstractString, meta, data::AbstractArray)
    hdus = copy(meta[:hdus])
    i = hdu(hdus, "SUBINT")
    sub = hdus[i]
    old = sub.data.DATA
    T = eltype(old)
    nchan, npol, nsub = meta[:nchan], meta[:npol], meta[:nsub]
    samples = if issearch(meta)
        expected = (nchan, npol, meta[:nsblk] * nsub)
        size(data) == expected ||
            throw(DimensionMismatch("data have size $(size(data)), expected $expected"))
        nbits = Int(meta[:nbits])
        nbits ∈ (1, 2, 4) ? pack(UInt8.(vec(data)); n = nbits, bitorder = :msb) : T.(vec(data))
    else
        expected = (meta[:nbin], nchan, npol, nsub)
        size(data) == expected ||
            throw(DimensionMismatch("data have size $(size(data)), expected $expected"))
        T.(vec(data))
    end
    # Back to FITSFiles' layout: the row first.
    dims = size(old)
    column = permutedims(reshape(samples, dims[2:end]..., dims[1]), (ndims(old), 1:(ndims(old) - 1)...))
    hdus[i] = quietly(() -> HDU{typeof(sub).parameters[1]}(sub.cards, merge(sub.data, (DATA = column,))))
    return atomically(tmp -> quietly(() -> write(tmp, hdus; check = false)), f)
end

include("timedomain.jl")

end
