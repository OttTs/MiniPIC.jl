## Nonlinear Landau Damping
#
# A strong plasma wave traps the electrons moving at nearly its phase velocity.
# The trapped electrons oscillate in the wave and return energy to it, so the
# damping stops and the field energy grows again.
#
# The setup is the same as in linear_damping.jl, but with α = 0.5 instead of
# α = 0.05:
#
#     f(x, v, t=0) = (1 + α cos(kx)) / L ⋅ exp(-v² / 2) / √(2π).
#
# The plasma frequency and thermal velocity are set to 1.

using MiniPIC
using Roots: find_zero
using Random: Xoshiro
using CSV, DataFrames
using GLMakie

## Set up the simulation
α = 0.5         # amplitude of the density perturbation
k = 0.5         # wave number of the perturbation
L = 2π / k      # domain length, exactly one wavelength
Nₚ = 100_000    # number of simulation particles

# Positions follow the density 1 + α cos(kx). Instead of drawing them at random,
# place the particles at evenly spaced quantiles of the cumulative distribution
# F, i.e. solve F(x) = y. This keeps the initial density free of noise.
F(x) = (x + α / k * sin(k * x)) / L
x = [find_zero(x -> F(x) - y, L * y) for y in ((1:Nₚ) .- 0.5) ./ Nₚ]

# Velocities are Maxwellian with thermal velocity one.
v = randn(Xoshiro(42), Nₚ)

p = Parameters(
    mesh_length=L,
    num_cells=256,
    time_step=0.02,
    num_steps=2_000,        # until t = 40, about 6 plasma periods
    charge=-1,
    mass=1,
    weighting=L / Nₚ,       # mean density of one, hence ωₚ = 1
    permittivity=1,
    do_MC_PIC=false,        # use the EC-PIC scheme
)

# The energies are written to nonlinear_damping.csv every 10 time steps, the
# particles to nonlinear_damping.jld2 at the first and last time step.
file_name = "nonlinear_damping"

## Run the simulation
simulate!(x, v; parameters=p, file_name, write_interval=10)

## Plot the results
output = CSV.read(file_name * ".csv", DataFrame)

fig = Figure(size=(1000, 650))

# Top: the field energy over time.
ax = Axis(fig[1, 1:2];
    title="Nonlinear Landau damping",
    xlabel="Time (1 / ωₚ)",
    ylabel="Electric field energy",
    yscale=log10,
)
lines!(ax, output.time, output.Epot)

# Bottom: the phase space at the first and last time step. The trapped
# electrons show up as vortices.
for (column, step) in enumerate((0, p.num_steps))
    x_snapshot, v_snapshot = read_particles(file_name, step)
    phase_ax = Axis(fig[2, column];
        title="Phase space at t = $(step * p.time_step)",
        xlabel="Position",
        ylabel="Velocity",
        limits=((0, L), (-5, 5)),
    )
    scatter!(phase_ax, x_snapshot, v_snapshot; markersize=2)
end

# Uncomment to save the figure
# save(file_name * ".png", fig)

fig
