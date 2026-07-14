include("../../src/HardSpheres.jl")

module definitions

export init_gas, update_positions!, time_step!, kB

using ..HardSpheres, StructArrays, StaticArrays, Random, Distributions

const kB = 1.380649E-23

"""
init_gas(N, L, R, m, T)
# Summary
Initializes `N` particles with mass `m` and radius `R` contained in a box of length `L` with a kinetic energy sampled from the Maxwell-Boltzmann distribution at temperature `T`.

# Arguments
- `N`: Total number of particles.
- `L`: Box length.
- `R`: Particle radius.
- `m`: Particle mass.
- `T`: Absolute temperature that determines the speed of the particles.

# Returns
An StructArray with the generated system.
"""
function init_gas(N::Integer, L::Real, R::Real, m::Real, T::Real)
	particles = Vector{Particle}(undef, N)
	pₚ = √(3*m*kB*T)
	scaling = L/2-R # Defines the volume where the particle can be generated.
	@inbounds for i in 1:N
		r = MVector{3,Float64}(rand(Uniform(-1,1),3) .* scaling)
		θ = rand() * π
		φ = rand() * 2π
		v = MVector{3,Float64}(pₚ/m * [sin(θ)*cos(φ), sin(θ)*sin(φ), cos(θ)])
		particles[i] = Particle(r, v, m, R)
	end
	return StructArray(particles)
end

"""
update_positions!(list,dt)
# Summary
Applies a rectilinear uniform movement for each particle.

# Arguments
- `list`: StructArray that contains the system.
- `dt`: Length of the time step.
"""
function update_positions!(list::StructArray{<:Particle}, dt::Real)
	list.r .+= list.v .* dt
end

"""
time_step!(list, dt, L)
# Summary
Applies a complete time_step by applying a rectilinear uniform movement for each particle using the function `update_positions!` and then applies collisions with the walls of the container and between particles of the system using the functions `walls!` and `àpply_collisions!` respectively.

# Arguments
- `list`: StructArray that contains the system.
- `dt`: Length of the time step.
- `L`: Length of the box.

# Returns
The number of collisions between particles.
"""
function time_step!(list::StructArray{<:Particle}, dt::Real, L::Real)
	update_positions!(list, dt)
	walls!(list, L)
	n_colls = apply_collisions!(list)
	return n_colls
end

end