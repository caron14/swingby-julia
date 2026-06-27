"""Transform inertial planar coordinates into a frame rotating at `omega`."""
function transform_to_rotating_coordinate_system(x; y, omega, time)
    phase = Float64(omega) .* time
    x_rot = x .* cos.(phase) .+ y .* sin.(phase)
    y_rot = .-x .* sin.(phase) .+ y .* cos.(phase)
    return x_rot, y_rot
end
