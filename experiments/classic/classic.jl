include("parameters.jl")
include("definitions.jl")

using GLMakie, .HardSpheres, .definitions, BenchmarkTools

N = 2500

T = 300
## Run 
gas = init_gas(N,L,R,m,T)
fig = Figure(size=(640,640),backgroundcolor = RGBf(0.98, 0.98, 0.98))
screen = display(fig; framerate=60,title="Hard Sphere Gas N=$N T=$T K",focus_on_show=true,fullscreen=true)
ax = Axis3(fig[1,1],protrusions = (0, 0, 10, 0),aspect=:equal,
              viewmode = :free,xspinesvisible=false,yspinesvisible=false,zspinesvisible=false)
hidedecorations!(ax)
set_lights!(ax, [DirectionalLight(colorant"rgb(255, 250, 237)", Vec3f(-3,6,-8))])
set_ambient_light!(ax, colorant"rgb(75, 81, 112)")
box = Rect3d(Vec3f(-L/2,-L/2,-L/2),Vec3f(L,L,L))
wireframe!(ax,box,color=:ghostwhite,alpha=.6,linewidth=1,transparency=true)
mesh!(ax,box,color=colorant"rgb(155, 155, 163)",alpha=.15,transparency=true,backlight=.5,shininess=70,specular=.4)
l = meshscatter!(ax,gas.r,markersize=gas.R,color=colorant"rgb(30, 157, 137)",shininess=20,backlight=.5)

record(fig, "demo.mp4", 1:500, framerate = 30) do i
	Makie.update!(l,arg1 = gas.r)
	time_step!(gas, dt, L)
end