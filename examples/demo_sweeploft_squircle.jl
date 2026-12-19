using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations

function makeMesh(τ=1.0)
    nc = 150 # Number of points on guide curve
    r = 5
    Vc = [GeometryBasics.Point{3,Float64}(r*cos(t), r*sin(t), 0.0) for t ∈ range(0, 2*π, nc)]

    # Define section curves
    np = 40 # Number of section points

    # Section 1
    V1 = squircle(2.0, np, τ; dir=:acw)
    Q = RotXYZ(-0.5*π, 0.0, 0.0) # Define a rotation tensor using Euler angles
    V1 = [Vc[1] + Q*v for v ∈ V1] # Rotate the coordinates

    # Section 2
    V2 = squircle(2.0, np, τ; dir=:acw)
    Q = RotXYZ(-0.5*π, 0.0, 0.0) # Define a rotation tensor using Euler angles
    V2 = [Vc[end] + Q*v for v ∈ V2] # Rotate the coordinates

    F, V = sweeploft(Vc, V1, V2; face_type=:quad, num_twist=3)
    F, V = mergevertices(F, V)

    K1, K2, U1, U2, H, G = mesh_curvature_polynomial(F, V; growsteps=2)
    return F, V, G
end

F, V, C = makeMesh(1.0)

#########
# Visualization
GLMakie.closeall()

cMap = :Spectral

markersize = 6
linewidth = 2

fig = Figure(size=(1600, 1600))
ax = Axis3(fig[1, 1], aspect=:data, title="Swept lofting")

stepRange1 = range(0.0, 1.0, 100)
hSlider1 = Slider(fig[2, 1], range=stepRange1, startvalue=0, linewidth=30)

hp1 = meshplot!(ax, F, V, color=C, transparency=false, colormap=cMap)

on(hSlider1.value) do τ
    F, V, C = makeMesh(τ)
    hp1[1] = GeometryBasics.Mesh(V, F)
    hp1.color = C
end

fig