using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations
using Comodo.LinearAlgebra
using Comodo.BSplineKit

GLMakie.closeall()

##

function makeKinkyCurve(r, n)
    V = [Point3(-10.0, 0.0, 0.0), Point3(0.0, 10.0, 0.0), Point3(10.0, 0.0, 0.0)]
    V = filletcurve(V; rMax=r, n=50)
    V = evenly_sample(V, n)
end

n = 25
r = 2.0
V = makeKinkyCurve(r, n)

e1, e2, e3 = rmf(V; e3_0=Vec3(0.0, 0.0, 1.0))
Q = basis2rot(e1[1], e2[1], e3[1])

# np = 0.5
# t = range(0.0, np*2.0*pi, ceil(Int, 60*np));
# V = [Point{3, Float64}(t, 2.0*sin(t), t/3.0) for t in t]
# V = evenly_sample(V, length(V))
# e1 = Point{3, Float64}(1.0, 0.0, 0.0)
# n1 = normalizevector(V[2]-V[1])
# Q = rotation_between(e1, n1)

nc = 25
rc = 7.0
t = circlerange(nc)
Vc = [Point{3, Float64}(0.0, rc*cos(t), rc*sin(t)) for t in t] # circlepoints(r, nc)
Vc = [V[1]+Q*v for v in Vc]

##

FC, VC = sweep(V, Vc; spline_order=2)
CC = repeat(1:length(V), inner=length(Vc))

VCn = fixsweepbuckle(VC, V, nc)

## Visualization
fig = Figure(size=(1600,900))
ax1 = AxisGeom(fig[1, 1], title = "Buckled sweep")
hp11 = lines!(ax1, V, linewidth = 4, color = :black)
hp12 = lines!(ax1, Vc, linewidth = 2, color = :red)
hp13 = meshplot!(ax1, FC, VC, color=CC, alpha=0.5, strokewidth=0.5, transparency=true)

ax2 = AxisGeom(fig[1, 2], title = "Fixed sweep")
hp21 = lines!(ax2, V, linewidth = 4, color = :black)
hp22 = lines!(ax2, Vc, linewidth = 2, color = :red)
hp23 = meshplot!(ax2, FC, VCn, color=CC, strokewidth=1.0)


stepRange = range(0.5, 10.0,100)
hSlider1 = Slider(fig[2, :], range = stepRange, startvalue = r, linewidth=30)
on(hSlider1.value) do r     
    V = makeKinkyCurve(r, n)
    FC, VC = sweep(V, Vc; spline_order=2)
    CC = repeat(1:length(V), inner=length(Vc))
    VCn = fixsweepbuckle(VC, V, nc)
    hp11[1] = V
    hp21[1] = V
    hp13[1] = GeometryBasics.Mesh(VC, FC)
    hp23[1] = GeometryBasics.Mesh(VCn, FC)
end

# for i in 1:nc
#     indCurve = i:nc:length(VCn)
#     lines!(ax2, VCn[indCurve], linewidth = 4, color = :green, depth_shift=-0.005f0)        
# end

# for i in 1:length(V)
#     indCurve = 1+(i-1)*nc:nc*i
#     lines!(ax2, VCn[indCurve], linewidth = 4, color = :red, depth_shift=-0.005f0)        
# end

screen = display(GLMakie.Screen(), fig)