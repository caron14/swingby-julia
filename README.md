# Swingby Challenge Julia

A Julia 1.10+ package for designing and verifying interplanetary transfers in the solar system.
It provides SPICE ephemerides, a 2D Lambert solver, numerical orbit propagation, launch window search, and patched-conic planar gravity-assist analysis.

The current package version is `0.2.0`. It is incompatible with the initial velocity and segmented propagation API of `0.1.x`.

## Examples

### Earth to Jupiter: Low C3 Candidate

We compared a total of 732 combinations of departure dates and flight times to Jupiter.
Departure dates ranged from 2020-01-01 to 2030-01-01 in 30-day increments, with six flight durations: 850, 900, 950, 1000, 1050, and 1100 days. Below is the candidate with the lowest C3 (characteristic energy at Earth departure).
Note that this is the minimum among the 732 discrete combinations explored, and is not a strictly optimized continuous global minimum.

![Earth to Jupiter planar transfer](docs/images/readme/earth_jupiter_2020/trajectory.png)

| Parameter | Value |
| --- | ---: |
| Launch Date | 2020-03-31 |
| Arrival Date | 2022-11-06 |
| Flight Duration | 950 days |
| Departure `v_inf` | 8.637 km/s |
| Arrival `v_inf` | 5.957 km/s |
| C3 | 74.597 km²/s² |
| Planar Arrival Error | 0.004 km |

### Earth to Mars

![Earth to Mars planar transfer](docs/images/readme/earth_mars_2022/trajectory.png)

| Parameter | Value |
| --- | ---: |
| Launch Date | 2022-09-23 |
| Arrival Date | 2023-06-10 |
| Flight Duration | 260 days |
| Departure `v_inf` | 4.239 km/s |
| Arrival `v_inf` | 2.046 km/s |
| C3 | 17.968 km²/s² |
| Planar Arrival Error | 0.040 km |

### Jupiter Transfer with Mars & Saturn Perturbations

Below are the results of the same Jupiter transfer when adding the direct and indirect gravitational accelerations of Mars and Saturn, corrected with 1 iteration of terminal shooting.

![Perturbed Earth to Jupiter planar transfer](docs/images/readme/earth_jupiter_perturbed_2020/trajectory.png)

| Parameter | Value |
| --- | ---: |
| Perturbing Bodies | Mars, Saturn |
| Departure `v_inf` | 8.637 km/s |
| Arrival `v_inf` | 5.958 km/s |
| C3 | 74.595 km²/s² |
| Planar Arrival Error | 1.708 km |
| Correction Iterations | 1 |

All transfers are `intercept` trajectories aimed at position-matching. You can regenerate these plots and values using the following command:

```bash
julia --project=. scripts/generate_readme_gallery.jl
```

## Computation Model

The state vectors consist of 4 elements in the `ECLIPJ2000` ecliptic plane:

```text
[x, y, vx, vy]
```

- Distance: km
- Velocity: km/s
- Time: s
- Reference Frame: Heliocentric `ECLIPJ2000`
- Ephemeris Correction: `NONE` (geometric states for dynamical calculation)

In addition to solar gravity, direct acceleration from specified third bodies and indirect acceleration of the Sun are calculated. Numerical integration is performed using `Vern9`.

This model is a 2D approximation targeting interplanetary transfers after Earth escape.
The following elements are not modeled:

- Launch from the planetary surface
- Escape burn from a parking orbit
- Out-of-plane positions and velocities (z-axis)
- Planetary orbit inclination
- 3D B-plane analysis

A transfer is classified as an `intercept` if only positions match. It is classified as a `rendezvous` only when the relative velocity at arrival is also sufficiently small.

## Setup

```bash
git clone <repository-url>
cd swingby_julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Upon first usage of SPICE, the leap-second and planetary kernels will be downloaded to `artifacts/kernels/` and validated via SHA-256:

- `naif0012.tls`
- `de432s.bsp`

## CLI

Jupiter Preset:

```bash
julia --project=. bin/swingby-sim.jl --target jupiter
```

Mars Preset:

```bash
julia --project=. bin/swingby-sim.jl --target mars
```

Specifying custom dates and output directory:

```bash
julia --project=. bin/swingby-sim.jl \
  --target jupiter \
  --launch-date 2022-10-13 \
  --travel-days 1000 \
  --output output_jupiter
```

If `--arrival-date` is specified, it takes precedence over `--travel-days`.

```text
--target jupiter|mars
--output DIR
--launch-date yyyy-mm-dd
--arrival-date yyyy-mm-dd
--travel-days DAYS
--path short|long
--direction prograde|retrograde
```

In a 2D zero-revolution Lambert problem, the path and rotation direction are not independent. Specifying geometrically incompatible combination of `path` and `direction` will result in an error.

The CLI displays the following metrics and outputs `trajectory.png`:

- Departure and arrival dates
- In-plane departure and arrival `v_inf`
- Departure C3
- In-plane arrival position error
- Classification (`intercept` or `rendezvous`)

## Basic API

```julia
using Dates
using SwingbyChallenge

config = Config()

design = design_transfer(
    config;
    departure="earth",
    target="jupiter",
    launch_date=DateTime(2022, 10, 13),
    arrival_date=DateTime(2022, 10, 13) + Day(1000),
    path=:short,
    direction=:prograde,
    correct=true,
)

println(transfer_summary(design))
save_results(config, design, "output_jupiter")
```

Setting `correct=true` corrects the initial 2D velocity components using a shooting method, using the Lambert solver output as a seed.

### Third-Body Perturbations

Since the departure and target bodies are treated as Lambert boundary conditions, they cannot be listed under `perturbers`.

```julia
design = design_transfer(
    config;
    departure="earth",
    target="jupiter",
    launch_date=DateTime(2022, 10, 13),
    arrival_date=DateTime(2022, 10, 13) + Day(1000),
    perturbers=["mars", "saturn"],
    correct=true,
)
```

```julia
state0 = PlanarState(
    ASTRONOMICAL_UNIT_KM,
    0.0,
    0.0,
    29.78,
)

maneuvers = [
    Maneuver(100 * SECONDS_PER_DAY, [0.01, -0.02]),
]

trajectory = propagate_orbit(
    config,
    state0;
    start_date=DateTime(2022, 1, 1),
    duration_s=365 * SECONDS_PER_DAY,
    perturbers=String[],
    maneuvers=maneuvers,
)
```

Instantaneous velocity changes can be specified via `Maneuver` objects containing elapsed seconds from the start of propagation and planar $\Delta v$.

### Launch Window Search

```julia
launch_dates = DateTime(2022, 9, 1):Day(5):DateTime(2022, 11, 30)

candidates, failures = search_launch_window(
    config;
    departure="earth",
    target="jupiter",
    launch_dates=launch_dates,
    travel_days=850:25:1050,
    top_n=10,
)

corrected, correction_failures = correct_best_candidates(
    config,
    candidates;
    count=3,
)
```

Candidates are ranked in order of C3, arrival `v_inf`, and arrival position error.

### 2D Gravity Assist (Swingby)

```julia
using StaticArrays

flyby = analyze_planar_flyby(
    config,
    "earth",
    @SVector [10.0, 0.0];
    periapsis_altitude=300.0,
    turn_side=:left,
)
```

This analysis uses a patched-conic approximation. Bodies whose current SPK kernels use barycenters (such as Jupiter) cannot be used for planet-centric flyby analyses and are explicitly rejected.

## Analysis Scripts

```bash
julia --project=. scripts/jupiter_analysis.jl
julia --project=. scripts/optimal_trajectory.jl
julia --project=. scripts/precise_optimization.jl
julia --project=. scripts/verify_rendezvous.jl
julia --project=. scripts/generate_readme_gallery.jl
```

## Testing

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

Standard tests run without network access using analytical ephemeris models to verify:

- Solar two-body orbit radius, energy, and period
- Direct and indirect gravitational acceleration of third bodies
- Short/long Lambert solutions and error branches
- Terminal shooting correction
- Maneuver epochs and avoidance of duplicate epoch saving
- Hohmann estimation and synodic periods
- Patched-conic turn angles
