using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations
using Comodo.LinearAlgebra

GLMakie.closeall()

for testCase = 1:5
    if testCase == 1
        # Define guide curve
        nc = 101 # Number of points on guide curve
        P = Vector{Point{3,Float64}}(undef, 4)
        P[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        P[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        P[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        P[4] = Point{3,Float64}(1.0, 1.0, 1.0)
        Vc = nbezier(P, nc) # Get Bezier fit points
        Vc = [vc .* 10 for vc in Vc]
        Vc = evenly_sample(Vc, nc)

        e1, e2, e3 = rmf(Vc; e3_0=Vec3(0.0, 0.0, 1.0))
        Q1 = basis2rot(e1[1], e2[1], e3[1])
        Q2 = basis2rot(e1[end], e2[end], e3[end])

        # Define section curves
        np = 50 # Number of section points
        cFun1(t) = 2.0 + 0.5 .* sin(3*t)
        V1 = circlepoints(cFun1, np; dir=:acw)
        V1 = evenly_sample(V1, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V1 = [Vc[1] + Q1*Q*v for v ∈ V1] # Rotate the coordinates

        V2 = circlepoints(cFun1, np; dir=:acw)
        V2 = evenly_sample(V2, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V2 = [Vc[end] + Q2*Q*v for v ∈ V2]
    elseif testCase == 2
        # Define guide curve
        nc = 75 # Number of points on guide curve
        P = Vector{Point{3,Float64}}(undef, 4)
        P[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        P[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        P[3] = Point{3,Float64}(2.0, 0.0, 0.0)
        P[4] = Point{3,Float64}(3.0, 0.0, 0.0)
        Vc = nbezier(P, nc) # Get Bezier fit points
        Vc = [vc .* 10 for vc in Vc]
        Vc = evenly_sample(Vc, nc)

        e1, e2, e3 = rmf(Vc; e3_0=Vec3(0.0, 0.0, 1.0))
        Q1 = basis2rot(e1[1], e2[1], e3[1])
        Q2 = basis2rot(e1[end], e2[end], e3[end])

        # Define section curves
        np = 35 # Number of section points
        cFun2(t) = 2.0 + 0.5 .* sin(3*t)
        V1 = circlepoints(cFun2, np; dir=:acw)
        V1 = evenly_sample(V1, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V1 = [Vc[1] + Q1*Q*v for v ∈ V1] # Rotate the coordinates

        V2 = circlepoints(cFun2, np; dir=:acw)
        V2 = evenly_sample(V2, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V2 = [Vc[end] + Q2*Q*v for v ∈ V2]
    elseif testCase == 3
        nc = 401 # Number of points on guide curve
        r = 10.0
        a = 4*π
        Vc = [Point{3,Float64}(r*cos(t), r*sin(t), 10.0*(t/(a/2))) for t ∈ range(0, a, nc)]

        e1, e2, e3 = rmf(Vc; e3_0=Vec3(0.0, 0.0, 1.0))
        Q1 = basis2rot(e1[1], e2[1], e3[1])
        Q2 = basis2rot(e1[end], e2[end], e3[end])

        # Define section curves
        np = 50 # Number of section points

        # Section 1
        cFun3(t) = 1.5 + 0.5 .* sin(3*t)
        V1 = circlepoints(cFun3, np; dir=:acw)
        V1 = evenly_sample(V1, np)

        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V1 = [Vc[1] + Q1*Q*v for v ∈ V1] # Rotate the coordinates

        # Section 2
        cFun4(t) = 4 + 1.5*sin(5*t)
        V2 = circlepoints(cFun4, np; dir=:acw)
        V2 = evenly_sample(V2, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles        
        V2 = [Vc[end] + Q2*Q*v for v ∈ V2] # Rotate the coordinates
    elseif testCase == 4
        nc = 3000 # Number of points on guide curve    
        t = range(0, 4.0*pi, nc)
        ff = 8.0
        rb = 6.0
        rc = rb/3
        r = [rb + rc*sin(ff*tt) for tt in t]
        Vc = [Point{3,Float64}(r[i]*cos(t[i]), r[i]*sin(t[i]), t[i]+rc*cos(ff*t[i])) for i in eachindex(t)]
        Vc = evenly_sample(Vc, nc)

        e1, e2, e3 = rmf(Vc; e3_0=Vec3(0.0, 0.0, 1.0))
        Q1 = basis2rot(e1[1], e2[1], e3[1])
        Q2 = basis2rot(e1[end], e2[end], e3[end])

        # Define section curves
        np = 150 # Number of section points

        # Section 1
        cFun5(t) = rc/3 + rc/5 .* sin(3*t)
        V1 = circlepoints(cFun5, np; dir=:acw)
        V1 = evenly_sample(V1, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V1 = [Vc[1] + Q1*Q*v for v ∈ V1] # Rotate the coordinates

        # Section 2
        cFun6(t) = rc/4 + rc/6*sin(5*t)
        V2 = circlepoints(cFun6, np; dir=:acw)
        V2 = evenly_sample(V2, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles        
        V2 = [Vc[end] + Q2*Q*v for v ∈ V2] # Rotate the coordinates
    elseif testCase == 5
        nc = 75 # Number of points on guide curve
        r = 8
        a = 1.5*π
        Vc = [Point{3,Float64}(r*cos(t), r*sin(t), 8.0*(t/(a/2))) for t ∈ range(0, a, nc)]

        e1, e2, e3 = rmf(Vc; e3_0=Vec3(0.0, 0.0, 1.0))
        Q1 = basis2rot(e1[1], e2[1], e3[1])
        Q2 = basis2rot(e1[end], e2[end], e3[end])

        # Define section curves
        np = 40 # Number of section points

        # Section 1
        cFun7(t) = 3 + 0.25 .* sin(3*t)
        V1 = circlepoints(cFun7, np; dir=:acw)
        V1 = evenly_sample(V1, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
        V1 = [Vc[1] + Q1*Q*v for v ∈ V1] # Rotate the coordinates

        # Section 2
        cFun8(t) = 5 + 0.5*sin(5*t)
        V2 = circlepoints(cFun8, np; dir=:acw)
        V2 = evenly_sample(V2, np)
        Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles        
        V2 = [Vc[end] + Q2*Q*v for v ∈ V2] # Rotate the coordinates
    end

    ##

    F, V = sweeploft(Vc, V1, V2; face_type=:quad, num_twist=0)
    C = repeat(1:length(V1), inner=length(Vc))
    ## Visualization
    cMap = Makie.Reverse(:Spectral)
    markersize = 6
    linewidth = 2

    CF = round.(Int, vertex2simplexdata(F, C))
    
    fig = Figure(size=(1600, 1600))
    ax = AxisGeom(fig[1, 1], title="Swept lofting")

    stepRange1 = 0:maximum(C)

    hSlider1 = Slider(fig[2, 1], range=stepRange1, startvalue=0, linewidth=30)

    # scatter!(ax, Vc,markersize=markersize,color=:black)
    hp1 = lines!(ax, Vc, linewidth=linewidth, color=:black)

    scatter!(ax, V1, markersize=markersize, color=:blue)
    hp2 = lines!(ax, V1, linewidth=linewidth, color=:blue)

    scatter!(ax, V2, markersize=markersize, color=:red)
    hp3 = lines!(ax, V2, linewidth=linewidth, color=:red)

    hp1 = meshplot!(ax, F, V, color=C, strokewidth=0.5, colormap=:Spectral)

    on(hSlider1.value) do stepIndex1
        hp1[1] = GeometryBasics.Mesh(V, F[CF .<= stepIndex1])
    end
    
    screen = display(GLMakie.Screen(), fig)
    GLMakie.set_title!(screen, "testCase = $testCase")
end