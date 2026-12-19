using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics

#=
This demo shows use of `basis2rot` which can be used to form a rotation matrix 
`R` to rotate from the current basis system to the one defined by the input 
basis vectors `e1`, `e2`, and `e3`.    
=#

## Set up basis 

β = π/6.0
e1n = Vec3(1.0, 0.0, 0.0)
e2n = Vec3(0.0,  cos(β), sin(β))
e3n = Vec3(0.0, -sin(β), cos(β))

# Compute rotation matrix 
R = basis2rot(e1n, e2n, e3n)

##

# Normal basis vector directions
e1 = Vec3(1.0, 0.0, 0.0)
e2 = Vec3(0.0, 1.0, 0.0)
e3 = Vec3(0.0, 0.0, 1.0)

# See if rotation the normal obtains the 
e1r = R*e1
e2r = R*e2
e3r = R*e3

## Visualization
fig = Figure(size=(1600, 900), fontsize=25)
ax1 = AxisGeom(fig[1, 1][1, 1], title="The basis vectors")
hp11 = dirplot(ax1, zero(Point3), e1n; color=:red)
hp12 = dirplot(ax1, zero(Point3), e2n; color=:green)
hp13 = dirplot(ax1, zero(Point3), e3n; color=:blue)
Legend(fig[1, 1][1, 2], [hp11, hp12, hp13], ["e1", "e2", "e3"])

ax2 = AxisGeom(fig[1, 2][1, 1], title="The basis vectors")
hp21 = dirplot(ax2, zero(Point3), e1r; color=:red)
hp22 = dirplot(ax2, zero(Point3), e2r; color=:green)
hp23 = dirplot(ax2, zero(Point3), e3r; color=:blue)
Legend(fig[1, 2][1, 2], [hp21, hp22, hp23], ["e1r", "e2r", "e3r"])


screen = display(GLMakie.Screen(), fig)