# Julia_Hard-Spheres_Gas

**WIP** A time-driven hard-sphere gas simulation written in pure Julia.

![Demo](demo.webp)

## Overview

The `HardSpheres` module contains the core functionality that is generally useful for hard-sphere gas simulations.

1. `Particle`: A mutable struct representing a particle.
2. `Walls!`: Detects particles that have crossed the boundaries of the simulation box, moves them back to the corresponding wall, and reflects the velocity component perpendicular to that wall.
3. `Periodic!`: Applies periodic boundary conditions.
4. `collision_test`: Checks for overlaps between particles in a pairwise fashion. In most cases, this function does not need to be called directly, as it is already used by `apply_collisions!`.
5. `apply_collisions!`: Uses `collision_test` to detect pairs of particles that should collide, rewinds them to the exact instant of contact, and then resolves the collision by applying an elastic collision.

Note that this module does not include functions for advancing the system in time, as the time integration strategy depends on the specific problem being simulated. Example implementations are provided in the `experiments` folder.

## Experiments

> [!CAUTION]
> To run the experiments, **Makie 0.24 or later is required**.

### Classic

This experiment simulates a hard-sphere gas confined within a rigid, adiabatic box. To provide additional insight into the system's behavior, two supplementary plots are included: a histogram of the particle speed, $|v|$, compared with the Maxwell–Boltzmann distribution, and a plot showing the number of particle collisions at each simulation step.

The additional functions required for this experiment are defined in `definitions.jl`, while the simulation parameters are specified in `parameters.jl`.
