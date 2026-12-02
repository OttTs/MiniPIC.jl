## Uniform Plasma
#
# A uniform Maxwellian plasma at rest should keep its temperature. This example
# compares how well MC-PIC and EC-PIC do that on a coarse grid
# (λᴅ / Δx = 0.08) and on a fine grid (λᴅ / Δx = 1.28).
#
# The electrons start evenly spaced with a Maxwellian velocity distribution on
# a periodic domain of length L.
#
# The plasma frequency is set to 1, so λᴅ equals the thermal velocity.

using MiniPIC
using Random: Xoshiro
using CSV, DataFrames
using GLMakie

## Set up the simulation
L = 16          # domain length
vₜ = 0.08       # thermal velocity, equal to the Debye length λᴅ
Nₚ = 100_000    # number of simulation particles

# Positions are evenly spaced, so the density is uniform without any noise.
x = collect(((1:Nₚ) .- 0.5) .* (L / Nₚ))

# Velocities are Maxwellian with thermal velocity vₜ and zero mean.
v = vₜ .* randn(Xoshiro(42), Nₚ)
v .-= sum(v) / Nₚ

# The simulation runs once per scheme on a coarse and on a fine grid. The
# temperatures are written to uniform_plasma_16_mc.csv etc. every 10 time steps.
grids = [16, 256]    # number of cells, Δx = 1 and Δx = 1/16
schemes = [
    (name="MC-PIC", suffix="mc", do_MC_PIC=true),
    (name="EC-PIC", suffix="ec", do_MC_PIC=false),
]
output_name(num_cells, scheme) = "uniform_plasma_$(num_cells)_$(scheme.suffix)"

## Run the simulations
for num_cells in grids, scheme in schemes
    local p = Parameters(
        mesh_length=L,
        num_cells=num_cells,
        time_step=0.05,
        num_steps=400,          # until t = 20, about 3 plasma periods
        charge=-1,
        mass=1,
        weighting=L / Nₚ,       # mean density of one, hence ωₚ = 1
        permittivity=1,
        do_MC_PIC=scheme.do_MC_PIC,
    )

    # simulate! changes x and v, so each run gets its own copy.
    simulate!(copy(x), copy(v);
        parameters=p,
        file_name=output_name(num_cells, scheme),
        write_interval=10,
    )
end

## Plot the results
fig = Figure(size=(1000, 400))

# One panel per grid, labeled with the number of cells per Debye length.
axes = map(enumerate(grids)) do (column, num_cells)
    Δx = L / num_cells
    ax = Axis(fig[1, column];
        title="Uniform plasma, λᴅ / Δx = $(vₜ / Δx)",
        xlabel="Time (1 / ωₚ)",
        ylabel="Temperature / initial temperature",
    )
    for scheme in schemes
        output = CSV.read(output_name(num_cells, scheme) * ".csv", DataFrame)
        lines!(ax, output.time, output.T ./ output.T[1]; label=scheme.name)
    end
    axislegend(ax; position=:lt)
    ax
end
linkaxes!(axes...)

# Uncomment to save the figure
# save("uniform_plasma.png", fig)

fig
