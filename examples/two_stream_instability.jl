## Two-Stream Instability
#
# Two electron streams moving through each other are unstable: a small density
# perturbation grows exponentially until the streams roll up into a vortex in
# phase space.
#
# The electrons start as two cold streams with the velocities ±v₀, both with a
# small cosine density perturbation of amplitude α and wave number k on a
# periodic domain of length L.
#
# The plasma frequency is set to 1.

using MiniPIC
using CSV, DataFrames
using GLMakie

## Set up the simulation
α = 0.01        # amplitude of the density perturbation
k = 0.6         # wave number of the perturbation
L = 2π / k      # domain length, exactly one wavelength
v₀ = 1.0        # velocity of the streams
Nₚ = 20_000    # number of simulation particles per stream

# Positions: shift evenly spaced particles by -α/k sin(kx). For small α, this
# gives the density 1 + α cos(kx) without any noise. Both streams start with
# the same positions.
x₀ = ((1:Nₚ) .- 0.5) .* (L / Nₚ)
x_stream = @. x₀ - α / k * sin(k * x₀)
x = [x_stream; x_stream]

# Velocities: the first stream moves at +v₀, the second at -v₀.
v = [fill(v₀, Nₚ); fill(-v₀, Nₚ)]

p = Parameters(
    mesh_length=L,
    num_cells=128,
    time_step=0.05,
    num_steps=800,          # until t = 40, about 6 plasma periods
    charge=-1,
    mass=1,
    weighting=L / 2Nₚ,      # mean density of one, hence ωₚ = 1
    permittivity=1,
    do_MC_PIC=false,        # use the EC-PIC scheme
)

# The energies are written to two_stream_instability.csv every 10 time steps,
# the particles to two_stream_instability.jld2 at the first and last time step.
file_name = "two_stream_instability"

## Run the simulation
simulate!(x, v; parameters=p, file_name, write_interval=10)

## Plot the results
output = CSV.read(file_name * ".csv", DataFrame)

# Linear theory for two cold streams: the unstable mode grows as E₀ exp(γt) with
#
#     γ² = (s - 2a² - 1) / 2,    s = √(8a² + 1),    a = k v₀ / ωₚ.
#
# It starts with the fraction (s - 1) / 4s of the initial field α / k. The field
# energy is quadratic in the field, so it grows as L/4 ⋅ E₀² exp(2γt).
a = k * v₀
s = sqrt(8a^2 + 1)
γ = sqrt((s - 2a^2 - 1) / 2)
E₀ = α / k * (s - 1) / 4s
theory = @. L / 4 * E₀^2 * exp(2γ * output.time)

fig = Figure(size=(1000, 650))

# Top: the field energy over time.
ax = Axis(fig[1, 1:2];
    title="Two-stream instability",
    xlabel="Time (1 / ωₚ)",
    ylabel="Electric field energy",
    yscale=log10,
)
lines!(ax, output.time, output.Epot; label="MiniPIC")
lines!(ax, output.time, theory; linestyle=:dash, label="Linear theory, ∝ exp(2γt)")
ylims!(ax, extrema(output.Epot) .* (0.5, 2))    # cut off the theory line
axislegend(ax; position=:rb)

# Bottom: the phase space at the first and last time step, one color per
# stream.
for (column, step) in enumerate((0, p.num_steps))
    x_snapshot, v_snapshot = read_particles(file_name, step)
    phase_ax = Axis(fig[2, column];
        title="Phase space at t = $(step * p.time_step)",
        xlabel="Position",
        ylabel="Velocity",
        limits=((0, L), (-3.5, 3.5)),
    )
    for stream in (1:Nₚ, Nₚ+1:2Nₚ)
        scatter!(phase_ax, x_snapshot[stream], v_snapshot[stream]; markersize=2)
    end
end

# Uncomment to save the figure
# save(file_name * ".png", fig)

fig
