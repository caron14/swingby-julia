using LinearAlgebra
using StaticArrays

struct LambertConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, error::LambertConvergenceError) =
    print(io, error.message)

function _stumpff_c(z::Float64)
    if z > 1e-8
        root = sqrt(z)
        return (1 - cos(root)) / z
    elseif z < -1e-8
        root = sqrt(-z)
        return (cosh(root) - 1) / (-z)
    end
    return 1 / 2 - z / 24 + z^2 / 720 - z^3 / 40_320
end

function _stumpff_s(z::Float64)
    if z > 1e-8
        root = sqrt(z)
        return (root - sin(root)) / root^3
    elseif z < -1e-8
        root = sqrt(-z)
        return (sinh(root) - root) / root^3
    end
    return 1 / 6 - z / 120 + z^2 / 5_040 - z^3 / 362_880
end

function _transfer_angle(
    r1::Vector2,
    r2::Vector2,
    path::Symbol,
    direction::Symbol,
)
    path in (:short, :long) ||
        throw(ArgumentError("path must be :short or :long"))
    direction in (:prograde, :retrograde) ||
        throw(ArgumentError("direction must be :prograde or :retrograde"))

    cosine = clamp(dot(r1, r2) / (norm(r1) * norm(r2)), -1.0, 1.0)
    base = acos(cosine)
    cross_z = r1[1] * r2[2] - r1[2] * r2[1]
    iszero(cross_z) &&
        throw(LambertConvergenceError("Lambert transfer plane is ambiguous"))
    short_direction = cross_z > 0 ? :prograde : :retrograde
    expected_direction = path == :short ?
                         short_direction :
                         (short_direction == :prograde ? :retrograde : :prograde)
    direction == expected_direction ||
        throw(ArgumentError(
            "$(path) path is $(expected_direction) for these planar endpoints; " *
            "path and direction are not independent in a zero-revolution 2D transfer",
        ))
    return path == :short ? base : 2pi - base
end

function _hohmann_collinear(
    r1::Vector2,
    r2::Vector2,
    tof::Float64,
    gm::Float64,
    direction::Symbol,
)
    radius1 = norm(r1)
    radius2 = norm(r2)
    semimajor = (radius1 + radius2) / 2
    expected_tof = pi * sqrt(semimajor^3 / gm)
    isapprox(tof, expected_tof; rtol=1e-8, atol=1e-3) ||
        throw(LambertConvergenceError(
            "collinear Lambert geometry is supported only for the Hohmann time of flight",
        ))
    tangent1 = Vector2(-r1[2], r1[1]) / radius1
    tangent2 = Vector2(-r2[2], r2[1]) / radius2
    sign_h = direction == :prograde ? 1.0 : -1.0
    speed1 = sqrt(gm * (2 / radius1 - 1 / semimajor))
    speed2 = sqrt(gm * (2 / radius2 - 1 / semimajor))
    return sign_h * speed1 * tangent1, sign_h * speed2 * tangent2
end

"""
Solve a zero-revolution two-dimensional Lambert boundary-value problem.

`path` and `direction` must describe a geometrically compatible planar branch.
"""
function solve_lambert_2d(
    r1_input,
    r2_input,
    tof::Real,
    gm::Real;
    path::Symbol=:short,
    direction::Symbol=:prograde,
    tolerance::Real=1e-10,
    max_iterations::Integer=100,
)
    r1 = Vector2(r1_input)
    r2 = Vector2(r2_input)
    tof_seconds = Float64(tof)
    mu = Float64(gm)
    tof_seconds > 0 || throw(ArgumentError("time of flight must be positive"))
    mu > 0 || throw(ArgumentError("gm must be positive"))
    norm(r1) > 0 && norm(r2) > 0 ||
        throw(ArgumentError("Lambert positions must be nonzero"))

    cosine = clamp(dot(r1, r2) / (norm(r1) * norm(r2)), -1.0, 1.0)
    if isapprox(cosine, -1.0; atol=1e-12)
        return _hohmann_collinear(
            r1,
            r2,
            tof_seconds,
            mu,
            direction,
        )
    elseif isapprox(cosine, 1.0; atol=1e-12)
        throw(LambertConvergenceError(
            "Lambert geometry with coincident position directions is singular",
        ))
    end

    angle = _transfer_angle(r1, r2, path, direction)
    a_parameter = sin(angle) * sqrt(
        norm(r1) * norm(r2) / (1 - cos(angle)),
    )
    abs(a_parameter) > eps(Float64) ||
        throw(LambertConvergenceError("Lambert transfer angle is singular"))

    target_time_term = sqrt(mu) * tof_seconds
    function time_residual(z)
        c = _stumpff_c(z)
        c > 0 || return NaN
        s = _stumpff_s(z)
        y = norm(r1) + norm(r2) + a_parameter * (z * s - 1) / sqrt(c)
        y >= 0 || return NaN
        computed = (y / c)^(3 / 2) * s + a_parameter * sqrt(y)
        return (computed - target_time_term) / target_time_term
    end

    lower = nothing
    upper = nothing
    previous_z = -4pi^2 + 1e-8
    previous_f = time_residual(previous_z)
    for z in range(-4pi^2 + 1e-8, 4pi^2 - 1e-8; length=8_001)
        f = time_residual(z)
        if isfinite(f) && isfinite(previous_f) && signbit(f) != signbit(previous_f)
            lower = previous_z
            upper = z
            break
        elseif isfinite(f) && abs(f) <= tolerance
            lower = z
            upper = z
            break
        end
        previous_z = z
        previous_f = f
    end
    lower === nothing &&
        throw(LambertConvergenceError("could not bracket the Lambert solution"))

    z_solution = lower
    if lower != upper
        f_lower = time_residual(lower)
        for _ in 1:max_iterations
            midpoint = (lower + upper) / 2
            f_midpoint = time_residual(midpoint)
            if abs(f_midpoint) <= tolerance ||
               abs(upper - lower) <= tolerance
                z_solution = midpoint
                break
            end
            if signbit(f_midpoint) == signbit(f_lower)
                lower = midpoint
                f_lower = f_midpoint
            else
                upper = midpoint
            end
            z_solution = midpoint
        end
        abs(time_residual(z_solution)) <= max(tolerance, 1e-9) ||
            throw(LambertConvergenceError(
                "Lambert solver did not converge within $(max_iterations) iterations",
            ))
    end

    c = _stumpff_c(z_solution)
    s = _stumpff_s(z_solution)
    y = norm(r1) + norm(r2) + a_parameter * (z_solution * s - 1) / sqrt(c)
    f = 1 - y / norm(r1)
    g = a_parameter * sqrt(y / mu)
    gdot = 1 - y / norm(r2)
    abs(g) > eps(Float64) ||
        throw(LambertConvergenceError("Lambert g function is singular"))
    v1 = (r2 - f * r1) / g
    v2 = (gdot * r2 - r1) / g
    return Vector2(v1), Vector2(v2)
end
