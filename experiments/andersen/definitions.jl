include("../../src/HardSpheres.jl")

module definitions

export init_gas, update_positions!, andersen!, time_step!, kB, T_inst

using ..HardSpheres, StructArrays, StaticArrays, Random, Distributions, LinearAlgebra

const kB = 1.380649E-23

"""
	init_gas(N, L, R, m, T)

Initializes `N` particles of mass `m` and radius `R` inside a cubic box of length `L`. The inicial velocities are initialized according to the Maxwell-Boltzmann distribution at temperature `T`.

# Arguments
- `N`: Total number of particles.
- `L`: Box length.
- `R`: Particle radius.
- `m`: Particle mass.
- `T`: Absolute temperature that determines the speed of the particles.

# Returns
An StructArray containing the system.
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

Advances each particle assuming uniform rectilinear movement.

# Arguments
- `list`: StructArray containing the system.
- `dt`: Length of the time step.
"""
function update_positions!(list::StructArray{<:Particle}, dt::Real)
	list.r .+= list.v .* dt
end

"""
	andersen!(list, T, ν)

Couples the system to an Andersen thermostat at temperature `T`.

# Arguments
- `list`: StructArray containing the system.
- `T`: Temperature of the heat bath.
-`ν`: Probability that a particle undergoes a stochastic collision with the heat bath during a time step.
"""
function andersen!(list, T, ν)
	for particle in list 
		if rand() < ν
			particle.v .= MVector{3,Float64}(rand(Normal(0, √(kB*T/particle.m)), 3))
		end
	end
end

"""
	time_step!(list, dt, L)

Performs a complete time step by first updating the particle positions using `update_positions!`, then handling collisions with the walls of the container using `walls!`, and resolving particle-particle collisions using `apply_collisions!`.

# Arguments
- `list`: StructArray containing the system.
- `dt`: Length of the time step.
- `L`: Length of the box.

# Returns
The number of collisions between particles.
"""
function time_step!(list::StructArray{<:Particle}, dt::Real, L::Real, T_bath::Real)
	update_positions!(list, dt)
	walls!(list, L)
	n_colls = apply_collisions!(list)
	ν = 2 * n_colls / (length(list))
	andersen!(list, T_bath, ν)
	return n_colls
end
"""
	T_inst(list)

Computes the temperature of the gas using the equipartition theorem.

# Arguments
- `list`: StructArray containing the system.

# Returns
The temperature of the gas.
"""
function T_inst(list)
	return sum(list.m / kB .* list.v ⋅ list.v) / (3 * length(list))
end

end