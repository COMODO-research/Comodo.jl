using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations
using Comodo.LinearAlgebra
using Comodo.BSplineKit

GLMakie.closeall()

##

## Set up example curve 
nc = 150 # Number of points on guide curve    
t = range(0.0, 2.0*pi, nc)
ff = 3.0 # Frequency of second spiral
rb = 8.0 # Main spiral radius
rc = rb/2 # Minor spiral radius
r = [rb + rc*sin(ff*tt) for tt in t]
V = [Point3(r[i]*cos(t[i]), r[i]*sin(t[i]), 2*t[i]+rc*cos(ff*t[i])) for i in eachindex(t)]
V = evenly_sample(V, nc)
spline_order = 4

e1, e2, e3 = rmf(V; e3_0=Vec3(0.0, 0.0, 1.0))
Q = basis2rot(e1[1], e2[1], e3[1])

nc = 35
rc = 1.0
t = circlerange(nc)
rFun(t) = 2 + 1.0 .* sin(4*t)
Vc = [Point{3, Float64}(0.0, rFun(t)*cos(t), rFun(t)*sin(t)) for t in t] # circlepoints(r, nc)
Vc = [V[1]+Q*v for v in Vc]

##

FC, VC = sweep(V, Vc; spline_order=2)
CC = repeat(1:length(V), inner=length(Vc))

## Visualization
## Visualization
fig = Figure(size=(1600,900))
ax1 = AxisGeom(fig[1, 1], title = "Swept surface and RMF")
hp11 = lines!(ax1, V, linewidth = 4, color = :black)
hp12 = lines!(ax1, Vc, linewidth = 2, color = :red)
hp1 = dirplot(ax1, V, e1; color=:red)
hp2 = dirplot(ax1, V, e2; color=:green)
hp3 = dirplot(ax1, V, e3; color=:blue)
hp13 = meshplot!(ax1, FC, VC, color=:white, alpha=0.5, strokewidth=0.0, transparency=true)

ax2 = AxisGeom(fig[1, 2], title = "Swept surface")
hp23 = meshplot!(ax2, FC, VC, color=CC, strokewidth=1.0)

stepRange = range(-4*pi, 4*pi, 201)
hSlider1 = Slider(fig[2, :], range = stepRange, startvalue = 0.0, linewidth=30)
on(hSlider1.value) do α     
    tDone = hSlider2.value[]
    t = collect(range(0.0, 1.0, length(V)))
    t[t.>tDone] .= tDone
    t./=tDone 

    FC, VC = sweep(V, Vc; spline_order=4, twist_angle=α, twist_factor=t)
    
    hp13[1] = GeometryBasics.Mesh(VC, FC)
    hp23[1] = GeometryBasics.Mesh(VC, FC)
end

stepRange = range(0.0, 1.0, 200)
hSlider2 = Slider(fig[3, :], range = stepRange, startvalue = 1.0, linewidth=30)
on(hSlider2.value) do tDone
    α = hSlider1.value[]
    t = collect(range(0.0, 1.0, length(V)))
    t[t.>tDone] .= tDone
    t./=tDone 

    FC, VC = sweep(V, Vc; spline_order=4, twist_angle=α, twist_factor=t)
   
    hp13[1] = GeometryBasics.Mesh(VC, FC)
    hp23[1] = GeometryBasics.Mesh(VC, FC)
end

screen = display(GLMakie.Screen(), fig)