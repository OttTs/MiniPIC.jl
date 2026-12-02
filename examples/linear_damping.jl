## Linear Landau Damping
#
# Landau damping is the collisionless damping of a plasma wave: electrons moving
# at nearly the phase velocity of the wave absorb its energy.
#
# The electrons start as a Maxwellian with a small cosine density perturbation
# of amplitude α and wave number k on a periodic domain of length L,
#
#     f(x, v, t=0) = (1 + α cos(kx)) / L ⋅ exp(-v² / 2) / √(2π).
#
# The resulting electric field energy oscillates and decays exponentially.
#
# The plasma frequency and thermal velocity are set to 1.
# For the nonlinear regime (α = 0.5), see nonlinear_damping.jl.

using MiniPIC
using Roots: find_zero
using CSV, DataFrames
using GLMakie

## Set up the simulation
α = 0.05        # amplitude of the density perturbation
k = 0.5         # wave number of the perturbation
L = 2π / k      # domain length, exactly one wavelength
Nₚ = 1_000_000    # number of simulation particles

# Positions follow the density 1 + α cos(kx). Instead of drawing them at random,
# place the particles at evenly spaced quantiles of the cumulative distribution
# F, i.e. solve F(x) = y. This keeps the initial density free of noise.
F(x) = (x + α / k * sin(k * x)) / L
x = [find_zero(x -> F(x) - y, L * y) for y in ((1:Nₚ) .- 0.5) ./ Nₚ]

# Velocities are Maxwellian with thermal velocity one.
v = randn(Nₚ)

plasma_period = 2π    # = 2π / ωₚ

p = Parameters(
    mesh_length=L,
    num_cells=1000,
    time_step=plasma_period / 100,
    num_steps=500,          # = 5 plasma periods
    charge=-1,
    mass=1,
    weighting=L / Nₚ,       # mean density of one, hence ωₚ = 1
    permittivity=1,
    do_MC_PIC=false,        # use the EC-PIC scheme
)

# The energies are written to linear_damping.csv after every time step.
file_name = "linear_damping"

## Run the simulation
simulate!(x, v; parameters=p, file_name)

## Plot the results
output = CSV.read(file_name * ".csv", DataFrame)

# Linear theory for k = 0.5: the electric field of the perturbed mode decays as
# E₀ exp(-γt) with γ = 0.1533 and E₀ = 0.3677 ⋅ 4α. The field energy is
# quadratic in the field, so its peaks follow L/4 ⋅ E₀² exp(-2γt).
#
# The simulation follows this line until the field energy reaches the noise
# level caused by the random velocities. More particles push that level down.
γ = 0.1533
E₀ = 0.3677 * 4α
theory = @. L / 4 * E₀^2 * exp(-2γ * output.time)

fig = Figure()
ax = Axis(fig[1, 1];
    title="Linear Landau damping",
    xlabel="Time (1 / ωₚ)",
    ylabel="Electric field energy",
    yscale=log10,
)
lines!(ax, output.time, output.Epot; label="MiniPIC")
lines!(ax, output.time, theory; linestyle=:dash, label="Linear theory, ∝ exp(-2γt)")
axislegend(ax)

# Uncomment to save the figure
# save(file_name * ".png", fig)

fig
