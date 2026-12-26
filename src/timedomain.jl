# Methods on TimeDomainRadioData's containers.

startmjd(meta) = meta[:stt_imjd] + (meta[:stt_smjd] + something(meta[:stt_offs], 0.0)) / 86400

function obsinfo(meta)
    keep = (:telescope, :src_name, :obs_mode, :stt_imjd, :stt_smjd, :stt_offs, :nbits)
    return ObservationInfo(;
        source = something(meta[:src_name], ""),
        telescope = something(meta[:telescope], ""),
        nbits = Int(something(meta[:nbits], 0)),
        extras = Dict{Symbol, Any}(k => meta[k] for k in keep),
    )
end

dmof(meta) = Float64(something(cardvalue(meta[:hdus][hdu(meta[:hdus], "SUBINT")], "DM"), 0.0))

"""
    loadpsrfits(DynamicSpectrum, f)

Load search-mode PSRFITS data with one polarisation as a `DynamicSpectrum`.
"""
function loadpsrfits(::Type{DynamicSpectrum}, f)
    meta, data = loadpsrfits(f)
    issearch(meta) || throw(ArgumentError("a DynamicSpectrum needs search-mode data"))
    meta[:npol] == 1 || throw(
        ArgumentError("a DynamicSpectrum needs one polarisation, not $(meta[:npol]): use loadpsrfits(f)"),
    )
    freqs = meta[:dat_freq][:, 1]
    foff = length(freqs) > 1 ? freqs[2] - freqs[1] : 1.0
    return DynamicSpectrum(
        data[:, 1, :], freqs[1], foff, meta[:tbin], startmjd(meta), dmof(meta), obsinfo(meta),
    )
end

"""
    loadpsrfits(FoldedCube, f)

Load fold-mode PSRFITS data with one polarisation as a `FoldedCube`, in
physical units, with the ephemeris of the file's `POLYCO` table.
"""
function loadpsrfits(::Type{FoldedCube}, f)
    meta, data = loadpsrfits(f; scaled = true)
    issearch(meta) && throw(ArgumentError("a FoldedCube needs fold-mode data"))
    meta[:npol] == 1 || throw(
        ArgumentError("a FoldedCube needs one polarisation, not $(meta[:npol]): use loadpsrfits(f)"),
    )
    hdus = meta[:hdus]
    i = findfirst(h -> extname(h) == "POLYCO", hdus)
    i === nothing && throw(ArgumentError("a FoldedCube needs the ephemeris of a POLYCO table"))
    poly = hdus[i].data
    eph = FoldEphemeris(Float64(poly.REF_F0[1]), 0.0, 0.0, Float64(poly.REF_MJD[1]))
    subtimes = meta[:offs_sub] .- meta[:tsubint] ./ 2
    return FoldedCube(
        data[:, :, 1, :], meta[:dat_freq][:, 1], subtimes, eph, dmof(meta), obsinfo(meta),
        NaN, Float64(something(meta[:tbin], NaN)),
    )
end
