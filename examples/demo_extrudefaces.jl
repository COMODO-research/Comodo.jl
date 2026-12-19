using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations
using Comodo.LinearAlgebra

GLMakie.closeall()

for testCase = 1:3
    if testCase == 1 
        plateDim = [10.0,10.0]
        plateElem = [5,5]
        F,V = quadplate(plateDim,plateElem)

        t = 6
        n = 4
        direction=:both
    elseif testCase == 2
        plateDim = [10.0,10.0]
        plateElem = [5,5]
        F,V = quadplate(plateDim,plateElem)
        F = quad2tri(F,V)

        t = 6
        n = 4
        direction=:positive
    elseif testCase == 3
        nc = 101 # Number of points on guide curve
        r = 8
        a = 3.0*π
        Vc = [GeometryBasics.Point{3, Float64}(r*cos(t),r*sin(t),12.0*(t/(a/2))) for t ∈ range(0,a,nc)]

        e1, e2, e3 = rmf(Vc; e3_0=Vec3(0.0, 0.0, 1.0))
        Q1 = basis2rot(e1[1], e2[1], e3[1])
        Q2 = basis2rot(e1[end], e2[end], e3[end])

        # Define section curves
        np = 50 # Number of section points

        # Section 1
        fn1(t) = 3 + 0.25.*sin(3*t)
        V1 = circlepoints(fn1, np; dir=:acw)
        V1 = evenly_sample(V1, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V1 = [Vc[1] + Q1*Q*v for v ∈ V1] # Rotate the coordinates

        # Section 2
        fn2(t) = 5 + 0.75*sin(5*t)
        V2 = circlepoints(fn2, np; dir=:acw)
        V2 = evenly_sample(V2, np)    
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V2 = [Vc[end] + Q2*Q*v for v ∈ V2] # Rotate the coordinates

    #########

        # face_type=:quad
        F,V = sweeploft(Vc,V1,V2; face_type=:quad, num_twist=0)

        t = 1
        n = 4
        direction=:positive
    end

    N = vertexnormal(F,V; weighting=:size)
    E, Ve = extrudefaces(F,V; extent=t, direction=direction, num_steps=n)

    FE = element2faces(E)

    ## Visualize mesh
    strokewidth=1
    fig = Figure(size=(1200,1200))
    ax1 = AxisGeom(fig[1, 1], title = "Input surface mesh")
    hp2 = meshplot!(ax1, F, V, strokewidth=strokewidth)
    # normalplot(ax1,F,V; scaleval=0.25)
    # hp2 = scatter!(ax1, Ve,markersize=15,color=:orange)
    # normalplot(ax1,FE,Ve; scaleval=0.25)

    ax2 = AxisGeom(fig[1, 2], title = "Extruded mesh")

    if isa(FE,Tuple)
        FE1s,V1s = separate_vertices(FE[1],Ve)
        FE2s,V2s = separate_vertices(FE[2],Ve)

        ind = reduce(vcat,FE[1])
        C1 = repeat(collect(1:n),inner=length(V))
        Cs1 = C1[ind]

        ind = reduce(vcat,FE[2])
        C2 = repeat(collect(1:n),inner=length(V))
        Cs2 = C2[ind]

        hp2 = meshplot!(ax2, FE1s, V1s, strokewidth=strokewidth, color=Cs1, colormap=:Spectral)    
        hp3 = meshplot!(ax2, FE2s, V2s, strokewidth=strokewidth, color=Cs2, colormap=:Spectral)
    #     normalplot(ax2,FE[1],Ve; scaleval=0.25)
    #     normalplot(ax2,FE[2],Ve; scaleval=0.25)
    else
        ind = reduce(vcat,FE)
        C = repeat(collect(1:n),inner=length(V))
        Cs = C[ind]
        FEs,Vs = separate_vertices(FE,Ve)
        hp2 = meshplot!(ax2, FEs, Vs, strokewidth=strokewidth, color=Cs, colormap=:Spectral)
        # normalplot(ax2,FE,Ve; scaleval=0.25)
    end
    screen = display(GLMakie.Screen(), fig)
    GLMakie.set_title!(screen, "testCase = $testCase")
end