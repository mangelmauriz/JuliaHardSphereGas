# Julia_Hard-Spheres_Gas

A time-driven hard-sphere gas simulation written in pure Julia.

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

### Andersen

This experiment aims to reproduce a canonical distribution by coupling the system to an Andersen thermostat. The Andersen thermostat is stochastic: at each time step, every particle has a probability `ν` of undergoing a collision event with the heat bath.

When a collision occurs, the particle velocity is replaced by a new velocity sampled from the Maxwell–Boltzmann distribution corresponding to the thermostat temperature. Each velocity component is independently drawn from a Gaussian distribution with variance
$$
\sigma^2 = \frac{k_B T_{\text{bath}}}{m}
$$

where $T_{\text{bath}}$ is the thermostat temperature, $m$ is the particle mass, and $k_B$ is the Boltzmann constant.

The parameter `ν` controls the coupling strength between the system and the thermal bath: larger values produce more frequent velocity randomizations and therefore a stronger coupling to the thermostat. In this experiment, `ν` was chosen as twice the number of particle collisions occurring at each time step divided by the total number of particles.

In this experiment two supplementary plots are provided: a histogram of the particle speed, $|v|$, compared with the Maxwell–Boltzmann distribution at a temperature $T_{\text{bath}}$, and a plot showing the temperature of the system compared with $T_{\text{bath}}$.

The additional functions required for this experiment are defined in `definitions.jl`, while the simulation parameters are specified in `parameters.jl`.
