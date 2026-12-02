# MiniPIC.jl

[![Build Status](https://github.com/OttTs/MiniPIC.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/OttTs/MiniPIC.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://OttTs.github.io/MiniPIC.jl/dev)

A minimal 1D electrostatic Particle-in-Cell (PIC) simulation package for Julia.

## Features

- **Vlasov-Poisson solver** for collisionless plasma simulations
- **Leapfrog integration** for symplectic time-stepping
- **Linear shape functions** for charge deposition and field interpolation
- **Periodic boundary conditions**
- **Two PIC schemes**: MC-PIC (momentum-conserving) and EC-PIC (energy-conserving)
- **Multi-threaded** particle operations using [Polyester.jl](https://github.com/JuliaSIMD/Polyester.jl)

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/OttTs/MiniPIC.jl")
```

## Quick Start

Linear Landau damping of a Maxwellian plasma with a small density perturbation:

```julia
using MiniPIC
using Roots: find_zero    # needs the Roots.jl package

α = 0.05        # amplitude of the density perturbation
k = 0.5         # wave number of the perturbation
L = 2π / k      # domain length
Nₚ = 100_000    # number of simulation particles

# Positions follow the density 1 + α cos(kx), velocities are Maxwellian.
F(x) = (x + α / k * sin(k * x)) / L
x = [find_zero(x -> F(x) - y, L * y) for y in ((1:Nₚ) .- 0.5) ./ Nₚ]
v = randn(Nₚ)

p = Parameters(
    mesh_length=L,
    num_cells=1000,
    time_step=2π / 100,
    num_steps=500,
    charge=-1,
    mass=1,
    weighting=L / Nₚ,
    permittivity=1,
    do_MC_PIC=false,    # use the EC-PIC scheme
)

simulate!(x, v; parameters=p, file_name="linear_damping")
```

More examples can be found in the [`examples`](examples) folder.

## Output

The simulation produces two output files:
- `linear_damping.csv` — Time series of kinetic and potential energy
- `linear_damping.jld2` — Particle data and parameters (HDF5-compatible)

Read results with:
```julia
using CSV, DataFrames
df = CSV.read("linear_damping.csv", DataFrame)

# Read particle data at specific simulation step
x_final, v_final = read_particles("linear_damping", 500)
```

## Documentation

For more details on the physical model and numerical methods, see the [documentation](https://OttTs.github.io/MiniPIC.jl/dev).

## License

MIT License