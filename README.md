# Julia_Hard-Spheres_Gas

**WIP** A time driven hard sphere gas simulation in pure Julia.

![Demo](demo.webp)

## Overview
The `HardSpheres` module contains all the functions that are more or less general for all kind of experiments with a `HardSpheres` gas.

1. `Particle`: A mutable struct meant to represent a particle.
2. `Walls!`: A function that detects the particles outside the boundaries of the box, moves them to the wall and reflects the component perpendicular to the respective wall.
3. `Periodic!`: Meant to simulate periodic boundary conditions.
4. `collision_test`: A function that checks pair-wise overlaps between spheres. Please note that there should not be needed to use this function alone as `apply_collisions!` already uses this function.
5. `apply_collisions!`: A function that uses `collision_test` for detecting particles that should collide, for evolving them backward in time right through the moment they are in contact. Then it applies an elastic collision in a pair-wise fashion.

Notice that in this module there is no functions for evolving the system in time as there are quite dependant of the problem we wish to simulate. In that regard, examples are provided in the folder `experiments`.

## Experiments
> [!CAUTION]
> In order to run the experiments, **Makie 0.24 or later is required**.
### Classic
In this experiment a hard sphere gas contained in a rigid and adiabatic box is simulated. In order to gain further insight, two additional plots are provided: a histogram of $|v|$ compared against the Maxwell-Boltzmann distribution; and a plot of the number of collisions between particles in each step.

The additional functions needed to carry over this experiment are defined in the file `definitions.jl` along with the parameters in the file `parameters.jl`.