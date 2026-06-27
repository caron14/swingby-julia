using Dates
using Downloads
using SHA
using SPICE

const DEFAULT_KERNEL_DIR = normpath(joinpath(@__DIR__, "..", "artifacts", "kernels"))
const LSK_URL = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/naif0012.tls"
const SPK_URL = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de432s.bsp"
const LSK_FILE = "naif0012.tls"
const SPK_FILE = "de432s.bsp"
const LSK_SHA256 = "678e32bdb5a744117a467cd9601cd6b373f0e9bc9bbde1371d5eee39600a039b"
const SPK_SHA256 = "363f32e14f5255359ac32c4d38080cf28ab55564a5e16696a75f63394b666e9b"

const _KERNELS_LOADED = Ref(false)
const _LOADED_KERNEL_DIR = Ref("")

function _verify_sha256(path::AbstractString, expected::AbstractString)
    actual = open(path, "r") do io
        bytes2hex(sha256(io))
    end
    actual == expected ||
        error("kernel checksum mismatch for $(path): expected $(expected), got $(actual)")
    return path
end

"""Download, verify, and load the pinned leap-second and planetary kernels."""
function ensure_kernels!(kernel_dir::AbstractString=DEFAULT_KERNEL_DIR)
    mkpath(kernel_dir)
    lsk = joinpath(kernel_dir, LSK_FILE)
    spk = joinpath(kernel_dir, SPK_FILE)
    normalized_dir = abspath(kernel_dir)

    if _KERNELS_LOADED[] &&
       _LOADED_KERNEL_DIR[] == normalized_dir &&
       isfile(lsk) &&
       isfile(spk)
        return (lsk=lsk, spk=spk)
    end

    isfile(lsk) || Downloads.download(LSK_URL, lsk)
    isfile(spk) || Downloads.download(SPK_URL, spk)
    _verify_sha256(lsk, LSK_SHA256)
    _verify_sha256(spk, SPK_SHA256)

    if !_KERNELS_LOADED[] || _LOADED_KERNEL_DIR[] != normalized_dir
        SPICE.furnsh(lsk)
        SPICE.furnsh(spk)
        _KERNELS_LOADED[] = true
        _LOADED_KERNEL_DIR[] = normalized_dir
    end
    return (lsk=lsk, spk=spk)
end

"""Convert a UTC `DateTime` to SPICE ephemeris seconds."""
function datetime_to_et(timestamp::DateTime)
    ensure_kernels!()
    value = Dates.format(timestamp, dateformat"yyyy-mm-ddTHH:MM:SS.sss")
    return SPICE.utc2et(value)
end

"""Return a body's planar ECLIPJ2000 state at ephemeris time `et`."""
function get_body_state_et(
    config::Config,
    et::Real,
    name::AbstractString;
    observer::AbstractString="SUN",
)
    ensure_kernels!()
    model = body(config, name)
    state, _ = SPICE.spkezr(
        model.spice_target,
        Float64(et),
        config.frame,
        "NONE",
        observer,
    )
    return PlanarState(state[1], state[2], state[4], state[5])
end

"""Return a body's planar ECLIPJ2000 state at a UTC timestamp."""
function get_body_state(
    config::Config,
    timestamp::DateTime,
    name::AbstractString;
    observer::AbstractString="SUN",
)
    return get_body_state_et(
        config,
        datetime_to_et(timestamp),
        name;
        observer=observer,
    )
end

"""Return planar states for each named body at all supplied ephemeris times."""
function get_body_state_timeseries(
    config::Config,
    et::AbstractVector{<:Real},
    names::Vector{String},
)
    result = Dict{String,Vector{PlanarState}}()
    for name in names
        result[name] = [get_body_state_et(config, t, name) for t in et]
    end
    return result
end
