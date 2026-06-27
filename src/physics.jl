using LinearAlgebra
using StaticArrays

const SECONDS_PER_DAY = 86_400.0
const ASTRONOMICAL_UNIT_KM = 149_597_870.7

struct Config
    bodies::Dict{String,BodyModel}
    frame::String
end

"""Construct the default ECLIPJ2000 planar dynamics configuration."""
function Config()
    bodies = Dict(
        "sun" => BodyModel("sun", "SUN", 1.32712440018e11, 696_000.0, true),
        "mercury" => BodyModel("mercury", "MERCURY", 22_031.86855, 2_439.7, true),
        "venus" => BodyModel("venus", "VENUS", 324_858.592, 6_051.8, true),
        "earth" => BodyModel("earth", "EARTH", 398_600.4354360959, 6_371.0, true),
        "mars" => BodyModel("mars", "MARS BARYCENTER", 42_828.375214, 3_390.0, false),
        "jupiter" => BodyModel("jupiter", "JUPITER BARYCENTER", 126_712_764.1, 69_911.0, false),
        "saturn" => BodyModel("saturn", "SATURN BARYCENTER", 37_940_584.84, 58_232.0, false),
        "uranus" => BodyModel("uranus", "URANUS BARYCENTER", 5_794_556.4, 25_362.0, false),
        "neptune" => BodyModel("neptune", "NEPTUNE BARYCENTER", 6_836_527.1, 24_622.0, false),
        "pluto" => BodyModel("pluto", "PLUTO BARYCENTER", 975.5, 1_185.0, false),
    )
    return Config(bodies, "ECLIPJ2000")
end

"""Return the normalized `BodyModel` named by `name`."""
function body(config::Config, name::AbstractString)
    normalized = lowercase(name)
    haskey(config.bodies, normalized) ||
        throw(ArgumentError("unknown body: $(name)"))
    return config.bodies[normalized]
end

"""
Evaluate heliocentric planar dynamics with direct and indirect third-body terms.
"""
function planar_equation_of_motion(u, p, t)
    r = Vector2(u[1], u[2])
    r_norm = norm(r)
    r_norm > body(p.config, "sun").radius ||
        throw(DomainError(r_norm, "spacecraft intersects the Sun"))

    sun = body(p.config, "sun")
    acceleration = -sun.gm * r / r_norm^3
    et = p.et0 + t

    for name in p.perturbers
        model = body(p.config, name)
        planet_r = p.state_provider(et, name).r
        relative_r = planet_r - r
        distance = norm(relative_r)
        if model.collision_supported && distance <= model.radius
            throw(DomainError(distance, "spacecraft intersects $(name)"))
        end
        acceleration += model.gm * (
            relative_r / distance^3 - planet_r / norm(planet_r)^3
        )
    end

    return @SVector [u[3], u[4], acceleration[1], acceleration[2]]
end
