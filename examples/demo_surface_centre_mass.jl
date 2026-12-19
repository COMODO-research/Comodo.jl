using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.StaticArrays
using Comodo.Statistics
using Comodo.LinearAlgebra
using FileIO

##

r = 10.0 # radius
n = 1 # Number of refinement iterations
F1, V1 = geosphere(n, r)
V1 = [v + Point3(5.0, 3.0, -2.0) for v in V1] # Arbitrary offset 

# Loading a mesh
fileName_mesh = joinpath(comododir(), "assets", "stl", "stanford_bunny_low.stl")
M = load(fileName_mesh)
F2 = [TriangleFace{Int}(f) for f in faces(M)]
V2 = GeometryBasics.coordinates(M)
F2, V2 = mergevertices(F2, V2)

F3, V3 = cube(1.0)
F3, V3 = subquad(F3, V3, 2)
V3 = [v + Point3(15.0, 13.0, -12.0) for v in V3] # Arbitrary offset 

# Loading a mesh
fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_quadrangulated.obj")
F4, V4 = import_obj_geom(fileName_mesh)
F4, V4 = mergevertices(F4, V4)
V4 = [v + Point3(15.0, 13.0, -12.0) for v in V4] # Arbitrary offset 

F5q, V5 = cube(1.0)
F5 = [F5q[1], F5q[2], F5q[3], TriangleFace{Int}(F5q[4][1], F5q[4][2], F5q[4][3]), TriangleFace{Int}(F5q[4][3], F5q[4][4], F5q[4][1]), F5q[5], F5q[6]]
F5, V5 = mergevertices(F5, V5)
V5 = [v + Point3(15.0, 13.0, -12.0) for v in V5] # Arbitrary offset 

# Loading a mesh
fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_control_mesh.obj")
F6, V6 = import_obj_geom(fileName_mesh)
F6, V6 = mergevertices(F6, V6)
V6 = [v + Point3(15.0, 13.0, -12.0) for v in V6] # Arbitrary offset 


# Get centre of mass 
V1C = surface_centre_mass(F1, V1)
V2C = surface_centre_mass(F2, V2)
V3C = surface_centre_mass(F3, V3)
V4C = surface_centre_mass(F4, V4)
V5C = surface_centre_mass(F5, V5)
V6C = surface_centre_mass(F6, V6)

## Visualization parameters
marker_size = 15

## Visualize mesh
GLMakie.closeall()

fig = Figure(size=(800, 800))

ax1 = AxisGeom(fig[1, 1], title="Triangulation centre of mass")
hp11 = meshplot!(ax1, F1, V1, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp12 = scatter!(ax1, V1C, markersize=marker_size, color=:blue)

ax2 = AxisGeom(fig[1, 2], title="Triangulation centre of mass")
hp21 = meshplot!(ax2, F2, V2, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp22 = scatter!(ax2, V2C, markersize=marker_size, color=:blue)

ax3 = AxisGeom(fig[2, 1], title="Quadrangulation centre of mass")
hp31 = meshplot!(ax3, F3, V3, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp32 = scatter!(ax3, V3C, markersize=marker_size, color=:blue)

ax4 = AxisGeom(fig[2, 2], title="Quadrangulation centre of mass")
hp41 = meshplot!(ax4, F4, V4, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp42 = scatter!(ax4, V4C, markersize=marker_size, color=:blue)

ax5 = AxisGeom(fig[3, 1], title="Mixed mesh centre of mass")
hp51 = meshplot!(ax5, F5, V5, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp52 = scatter!(ax5, V5C, markersize=marker_size, color=:blue)

ax6 = AxisGeom(fig[3, 2], title="Mixed mesh centre of mass")
hp61 = meshplot!(ax6, F6, V6, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp62 = scatter!(ax6, V6C, markersize=marker_size, color=:blue)

screen = display(GLMakie.Screen(), fig)