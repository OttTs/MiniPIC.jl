# MiniPIC.jl

A minimal 1D electrostatic Particle-in-Cell (PIC) simulation package for Julia.

## Overview

MiniPIC.jl provides a simple yet efficient implementation of the particle-in-cell method for simulating collisionless plasmas. It solves the Vlasov-Poisson system using:

- **Leapfrog integration** for particle trajectories
- **Second-order finite differences** for the Poisson equation
- **Linear shape functions** for charge deposition and field interpolation
- **Periodic boundary conditions**

The package supports two PIC schemes:
- **MC-PIC** (Momentum-Conserving): Standard PIC with centered electric field nodes
- **EC-PIC** (Energy-Conserving): PIC with staggered electric field nodes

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

More examples can be found in the [`examples`](https://github.com/OttTs/MiniPIC.jl/tree/main/examples) folder.

## Contents

```@contents
Pages = ["physical-model.md", "numerics.md", "api.md"]
Depth = 2
```