## Cold Beam Instability
#
# A cold electron beam drifting through a uniform background is physically
# stable.
#
# MC-PIC conserves momentum, so the beam keeps its drift and the total energy
# grows. EC-PIC only conserves energy, so heat is taken from the drift
# and the beam stops.
#
# The electrons start evenly spaced with the velocity v₀ on a periodic domain
# of length L.
#
# The plasma frequency is set to 1.

using MiniPIC
using CSV, DataFrames
using GLMakie

## Set up the simulation
L = 64          # domain length
v₀ = 0.2        # velocity of the beam
Nₚ = 8192       # number of simulation particles

# Positions are evenly spaced, so the density is uniform without any noise.
x = collect(((1:Nₚ) .- 0.5) .* (L / Nₚ))

# Velocities: all particles move at v₀, the beam is cold.
v = fill(v₀, Nₚ)

plasma_period = 2π    # = 2π / ωₚ

# The simulation runs once per scheme. The energies are written to
# cold_beam_mc.csv and cold_beam_ec.csv after every time step.
schemes = [
    (name="MC-PIC", file_name="cold_beam_mc", do_MC_PIC=true),
    (name="EC-PIC", file_name="cold_beam_ec", do_MC_PIC=false),
]

## Run the simulations
for scheme in schemes
    local p = Parameters(
        mesh_length=L,
        num_cells=64,           # cell size Δx = 1
        time_step=plasma_period / 100,
        num_steps=8000,         # = 80 plasma periods
        charge=-1,
        mass=1,
        weighting=L / Nₚ,       # mean density of one, hence ωₚ = 1
        permittivity=1,
        do_MC_PIC=scheme.do_MC_PIC,
    )

    # simulate! changes x and v, so each run gets its own copy.
    simulate!(copy(x), copy(v); parameters=p, file_name=scheme.file_name)
end

## Plot the results
fig = Figure(size=(850, 700))
thermal_ax = Axis(fig[1, 1];
    title="Cold beam instability",
    ylabel="Thermal energy / initial energy",
)
drift_ax = Axis(fig[2, 1]; ylabel="Drift energy / initial energy")
total_ax = Axis(fig[3, 1]; xlabel="Time (1 / ωₚ)", ylabel="Total energy / initial energy")
linkxaxes!(thermal_ax, drift_ax, total_ax)

for scheme in schemes
    output = CSV.read(scheme.file_name * ".csv", DataFrame)

    # Split the kinetic energy into the energy of the mean velocity u (drift)
    # and of the velocity spread around it (thermal). The temperature T is
    # defined by k_B T = m ⟨(v - u)²⟩, and the mass is one.
    drift = @. output.u^2 / v₀^2
    thermal = @. BOLTZMANN_CONSTANT * output.T / v₀^2
    total = (output.Ekin .+ output.Epot) ./ output.Ekin[1]

    lines!(thermal_ax, output.time, thermal; label=scheme.name)
    lines!(drift_ax, output.time, drift)
    lines!(total_ax, output.time, total)
end

axislegend(thermal_ax; position=:lt)

# Uncomment to save the figure
# save("cold_beam.png", fig)

fig
