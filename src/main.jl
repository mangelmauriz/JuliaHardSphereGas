module HardSphere

using StaticArrays, StructArrays, LinearAlgebra
mutable struct Particle
	r::MVector{3,Float64}
	v::MVector{3,Float64}
	m::Float64
	R::Float64
end

function walls!(list::StructArray{<:Particle}, L)
	@inbounds for particle in list
		threshold = L/2 - particle.R
	
		for dim in 1:3
			if particle.r[dim] > threshold
				particle.r[dim] = threshold
				particle.v[dim] = -particle.v[dim]
			
			elseif particle.r[dim]<-threshold
				particle.r[dim]=-threshold
				particle.v[dim]=-particle.v[dim]
			end
		end
	end
end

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

function apply_collisions!(list::StructArray{<:Particle})
	colls = collision_test(list)
	@inbounds for (i,j) in colls
		rij = list[i].r - list[j].r
		r_mod = norm(rij)
		r̂ = rij / r_mod
		vij = list[i].v - list[j].v
		v⊥ = dot(vij, r̂)
		v_mod = norm(vij)
		cosine = (v⊥)/(v_mod)
		d_overlap = r_mod * cosine + √((list[i].R + list[j].R)^2 - (r_mod^2 * (cosine^2 - 1)))
		t_overlap = d_overlap / v_mod
		impulse = 2 * v⊥ / (1 / list[i].m + 1 / list[j].m)
		list[i].r .-= list[i].v * t_overlap
		list[j].r .-= list[j].v * t_overlap
		list[i].v .= list[i].v - (impulse / list[i].m) * r̂
		list[i].r .+= list[i].v * t_overlap
		list[j].v .= list[j].v + (impulse / list[j].m) * r̂
		list[j].r .+= list[j].v * t_overlap
	end
	return length(colls)
end

end
