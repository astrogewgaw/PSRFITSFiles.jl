<div align="center">
<h1><code>PSRFITSFiles.jl</code></h1>
<h4><i>I/O for PSRFITS search-mode and fold-mode files, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

This package reads and writes [**PSRFITS**][psrfits] files, the FITS-based format for pulsar data, in search mode and in fold mode. It is built on the pure-Julia [**`FITSFiles.jl`**][fitsfiles].

Install it by typing and running:

```bash
] add PSRFITSFiles
```

in the Julia REPL.

## Usage

```julia
using PSRFITSFiles

meta, data = loadpsrfits("obs.sf")               # search mode: nchan × npol × nsamples
meta, data = loadpsrfits("obs.ar")               # fold mode: nbin × nchan × npol × nsub
meta, data = loadpsrfits("obs.ar"; scaled = true)  # in physical units: data × DAT_SCL + DAT_OFFS

meta[:nchan], meta[:tbin], meta[:dat_freq]       # header values and columns
savepsrfits("new.sf", meta, data)                # with the data replaced
```

Search-mode samples are read as stored: 1, 2 and 4-bit samples are unpacked (most significant bits first, as PSRFITS requires), 8-bit samples are `UInt8`, 16-bit `Int16` and 32-bit `Float32`. `meta[:hdus]` holds every HDU of the file (`HISTORY`, `POLYCO`, `PSRPARAM`, …), so saving writes the file back byte for byte, with only the data replaced. A value that does not fit is an error, and nothing is written: files are written atomically.

## TimeDomainRadioData

Files with one polarisation also load into the containers of [**`TimeDomainRadioData.jl`**][tdd]:

```julia
using PSRFITSFiles, TimeDomainRadioData

ds = loadpsrfits(DynamicSpectrum, "obs.sf")    # search mode
cube = loadpsrfits(FoldedCube, "obs.ar")       # fold mode, with the POLYCO table's ephemeris
```

## Testing

The test files, and the values every implementation must read from them, are shared with the [**Rust `priwo`**][priwo.rs], whose values are checked against `cfitsio`. The tests read them from a checkout of it next to this one (`../../rs/priwo/tests/data`), or from wherever `PRIWO_PSRFITS_DATA` points.

</div>

[psrfits]: https://www.atnf.csiro.au/research/pulsar/psrfits_definition/Psrfits.html
[fitsfiles]: https://github.com/JuliaAstro/FITSFiles.jl
[tdd]: https://github.com/astrogewgaw/TimeDomainRadioData.jl
[priwo.rs]: https://github.com/astrogewgaw/priwo.rs
[gitmoji]: https://gitmoji.dev
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/PSRFITSFiles.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/PSRFITSFiles.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/PSRFITSFiles.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/PSRFITSFiles.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/PSRFITSFiles.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/PSRFITSFiles.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
