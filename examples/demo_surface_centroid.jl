using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using FileIO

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

r = 20.0 # radius
pointSpacing = r/10.0
F3, V3 = quadsphere(r, pointSpacing)
F3, V3 = cube(1.0)
F3, V3 = subquad(F3, V3, 2)
V3 = [v + Point3(5.0, 3.0, -2.0) for v in V3] # Arbitrary offset 

# Loading a mesh
fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_quadrangulated.obj")
M = load(fileName_mesh)
F4, V4 = import_obj_geom(fileName_mesh)
F4 = [QuadFace{Int}(f) for f in F4]
F4, V4 = mergevertices(F4, V4)

# Get centroids 
V1C = surface_centroid(F1, V1)
V2C = surface_centroid(F2, V2)
V3C = surface_centroid(F3, V3)
V4C = surface_centroid(F4, V4)

## Visualization parameters
marker_size = 15

## Visualize mesh
GLMakie.closeall()

fig = Figure(size=(800, 800))

ax1 = AxisGeom(fig[1, 1], title="Triangulation centroid")
hp11 = meshplot!(ax1, F1, V1, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp12 = scatter!(ax1, V1C, markersize=marker_size, color=:blue)

ax2 = AxisGeom(fig[1, 2], title="Triangulation centroid")
hp21 = meshplot!(ax2, F2, V2, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp22 = scatter!(ax2, V2C, markersize=marker_size, color=:blue)

ax3 = AxisGeom(fig[2, 1], title="Quadrangulation centroid")
hp31 = meshplot!(ax3, F3, V3, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp32 = scatter!(ax3, V3C, markersize=marker_size, color=:blue)

ax4 = AxisGeom(fig[2, 2], title="Quadrangulation centroid")
hp41 = meshplot!(ax4, F4, V4, color=(:white, 0.25), transparency=true, strokewidth=0.5)
hp42 = scatter!(ax4, V4C, markersize=marker_size, color=:blue)



fig