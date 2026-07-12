module HardSpheres

using StaticArrays, StructArrays, LinearAlgebra

export Particle, walls!, collision_test, apply_collisions!

"""
Particle
# Summary
A mutable struct that represents a particle in the gas.
# Arguments
- `r`: Center position.
- `v`: Particle speed.
- `m`: Mass.
- `R`: Particle radius.
"""
mutable struct Particle
	r::MVector{3,Float64}
	v::MVector{3,Float64}
	m::Float64
	R::Float64
end

"""
walls!(list, L)
# Summary
Checks if the particles are out of boundaries, displace them to the wall and reflect the velocity component perpendicular to the wall.
# Arguments
- `list`: StructArray that contains the system.
- `L`: Length of the box.
"""
function walls!(list::StructArray{<:Particle}, L)
	@inbounds for particle in list
		threshold = L/2 - particle.R # Distance between particle and a wall when both are in contact.
	
		for dim in 1:3
			if abs(particle.r[dim]) > threshold
				particle.r[dim] = sign(particle.r[dim]) * threshold
				particle.v[dim] = -particle.v[dim]
			end
		end
	end
end

"""
periodic!(list, L)
# Summary
Checks if the particles are out of boundaries and displace them to the opposite wall.
# Arguments
- `list`: StructArray that contains the system.
- `L`: Length of the box.
"""
function periodic!(list::StructArray{<:Particle}, L::Real)
	@inbounds for particle in list
		threshold = L/2 - particle.R # Distance between particle and a wall when both are in contact.
	
		for dim in 1:3
			if abs(particle.r[dim]) > threshold
				particle.r[dim] = -sign(particle.r[dim]) * threshold
			end
		end
	end
end

"""
collision_test(list)
# Summary
Returns a list with overlaping particles.
# Arguments
- `list`: StructArray that contains the system.
# Returns
A list of tuples with the particles that are overlaping.
"""
function collision_test(list::StructArray{<:Particle})
	list_coll = Tuple{Int, Int}[]
	for i in 1:(length(list)-1)
		for j in (i+1):length(list)
			dist = list[j].R + list[i].R
			vij = list[i].v - list[j].v
			rij = list[i].r - list[j].r
			if rij ⋅ rij < dist^2 && vij ⋅ rij < 0
				push!(list_coll, (i,j))
			end
		end
	end
	return list_coll
end	

"""
apply_collisions!(list)
# Summary
Performs a pairwise check of overlaping particles with `collision_test`, moves them to the time they are in contact, and applies an ellastic collision.
# Arguments
- `list`: StructArray that contains the system.
# Returns
The number of collisions between particles.
"""
function apply_collisions!(list::StructArray{<:Particle})
	colls = collision_test(list)
	@inbounds for (i,j) in colls
		rij = list[i].r - list[j].r
		vij = list[i].v - list[j].v
		a = vij ⋅ vij
		b = -2 * rij ⋅ vij
		c = rij ⋅ rij - (list[i].R + list[j].R)^2
		∆ = b^2 - 4*a*c
		if ∆ < 0 || a ≈ 0 continue; end
		t_overlap = (b - √∆) / (2*a)
		# Moves the particle back in time where they are in contact
		list[i].r .-= list[i].v * t_overlap
		list[j].r .-= list[j].v * t_overlap
		rij = list[i].r - list[j].r
		r_mod = norm(rij)
		r̂ = rij / r_mod
		v⊥ = vij ⋅ r̂
		J = 2 * v⊥ / (1 / list[i].m + 1 / list[j].m) # Momentum change caused by the collision
		list[i].v .-= (J / list[i].m) * r̂
		list[i].r .+= list[i].v * t_overlap
		list[j].v .+= (J / list[j].m) * r̂
		list[j].r .+= list[j].v * t_overlap
	end
	return length(colls)
end

end