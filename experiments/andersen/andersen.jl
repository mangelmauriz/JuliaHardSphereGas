include("parameters.jl")
include("definitions.jl")

using GLMakie, .HardSpheres, .definitions, LinearAlgebra, Statistics

N = 2500

T = 373
T_bath = 393

## Histogram calculations
nbins = min(floor(Int, sqrt(N)), 20)
vp = √(2kB*T_bath/m)
σ = √(kB*T_bath/m * (3 - 8/π)) # Used to determine limits.
v_lim = vp + 3.25 * σ
Δv = v_lim / nbins
hist_range = 0:Δv:(vp+3.25*σ)
# Expected number of particles with speed |v|
f(v) = N * Δv * √((2m^3)/(π*(kB*T_bath)^3))v^2*exp(-m*v^2/(2*kB*T_bath))

## Run simulation
gas = init_gas(N,L,R,m,T)
fig = Figure(size=(840,640),backgroundcolor = RGBf(0.98, 0.98, 0.98))
# Creates the 3d visualization axis.
screen = display(fig; framerate=60,title="Hard Sphere Gas N=$N T=$T K",focus_on_show=true)

ax = Axis3(
	fig[2,2],protrusions = (0, 0, 0, 0),
    viewmode = :free,xspinesvisible=false,yspinesvisible=false,zspinesvisible=false, perspectiveness=0.4,
	aspect=:equal,
	title = "Visualization"
)
hidedecorations!(ax)
Box(fig[2, 2], color = :transparent, strokecolor = :black) # box limiting the hard spheres axis

# Defines fancy lighting for the visualization
set_lights!(ax, [DirectionalLight(colorant"rgb(255, 250, 237)", Vec3f(8,10,-8)), DirectionalLight(colorant"rgb(205, 200, 197)", Vec3f(8,12,12)) ]) 
set_ambient_light!(ax, colorant"rgb(75, 81, 112)")
# Creates the box containing the gas.
box = Rect3d(Vec3f(-L/2,-L/2,-L/2),Vec3f(L,L,L))
wireframe!(ax,box,color=:ghostwhite,alpha=.6,linewidth=1,transparency=true)
mesh!(ax,box,color=colorant"rgb(155, 155, 163)",alpha=.2,transparency=true,backlight=.5,shininess=70,specular=.4)

# Renders the particles of the gas to be animated.
positions = meshscatter!(ax,gas.r,markersize=gas.R,color=colorant"rgb(30, 157, 137)",shininess=20,backlight=.5)

# Creates the axis for the histogram.
ax_hist = Axis(fig[2,1], xlabel = "Speed [m/s]", ylabel = "Particle count")
xlims!(ax_hist,(0,vp+3.5*σ))
ylims!(ax_hist,(0,1.5 * f(vp)))

# Histogram of particle speeds and the corresponding Maxwell–Boltzmann distribution.
histogram = hist!(ax_hist, norm.(gas.v), bins=0:Δv:v_lim,normalization=:none, color=:values, label = "Instantaneous distribution")

th_curve = lines!(ax_hist,(0:(Δv/100):v_lim),f.((0:(Δv/100):v_lim)),color=:crimson, label="Maxwell Boltzmann distribution")

Legend(fig[1,1], ax_hist; position=:ct, orientation=:horizontal)

# Plots the temperature as a function of time.
temperature_list = [T_inst(gas)]
temp = 0.0 # Temperature at each step.
time_arr = [0.0]
elapsed_time = 0.0 # Elapsed simulation time.

ax_temp = Axis(fig[3,:],xlabel = "Time [s]", ylabel = "Temperature [K]")
xlims!(ax_temp, [time_arr[1],elapsed_time + 10 * dt])
temperature_t = lines!(ax_temp, elapsed_time, temp, color = :crimson)
hlines!(ax_temp,T_bath, linestyle = :dash,label=rich("T", subscript("bath")))
axislegend(ax_temp,position=:rb,framevisible=false)
# Configures the layout.
rowsize!(fig.layout, 3, Relative(1/5))
colsize!(fig.layout, 2, Aspect(2,1))
vis_labels = Label(
    fig[2,2],
	"N = $N\nT = $(round(temp, digits=2)) K",
    tellwidth = false,
    tellheight = false,
    halign = :left,
    valign = :bottom,
    justification = :left,
    padding = (5, 15, 15, 24)
)

while isopen(screen)
	Makie.update!(positions, arg1 = gas.r)
	Makie.update!(histogram, arg1 = norm.(gas.v))
	vis_labels.text[] = "N = $N\nT = $(round(temp, digits=2)) K" # updates in real time the temperature display.
	time_step!(gas, dt, L, T_bath)
	temp = T_inst(gas)
	elapsed_time += dt
	push!(time_arr, elapsed_time)
	push!(temperature_list, temp)
	Makie.update!(temperature_t, arg1 = time_arr, arg2 = temperature_list)
	xlims!(ax_temp,0, elapsed_time + 100*dt)
	ylims!(ax_temp)
	sleep(1E-5)
end

T_inst(gas)
