using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.LinearAlgebra
using Comodo.BSplineKit
#=
This demo shows use of the `rmf` function to compute a rotation minimising 
frame. The input is a 3D curve and the output is a triplet of vectors containing 
mutually orthogonal vectors `e1`, `e2`, and `e3` for each point on the curve. 
The vector `e1` points along the curve while the vectors `e2` and `e3` are 
orthogonal to the curve.   
=#

GLMakie.closeall() # Close all figures 

for testCase = 1:2
    if testCase==1 # A multilinear curve with sharp corners
        V = [Point{3,Float64}(0.0, 0.0, 0.0)]
        for i=1:15
            push!(V, V[end]+Point{3,Float64}(0.25, 0.0, 0.0))
        end

        for i=1:15
            push!(V, V[end]+Point{3,Float64}(0.0, 0.25, 0.0))
        end

        for i=1:15
            push!(V, V[end]+Point{3,Float64}(0.0, 0.0, 0.25))
        end

        for i=1:15
            push!(V, V[end]+Point{3,Float64}(-0.25, 0.0, 0.0))
        end

        for i=1:15
            push!(V, V[end]+Point{3,Float64}(0.0, -0.25, 0.0))
        end
        spline_order = 2        
    elseif testCase==2 # A smooth curve 
        ## Set up example curve 
        nc = 100 # Number of points on guide curve    
        t = range(0.0, 2.0*pi, nc)
        ff = 3.0 # Frequency of second spiral
        rb = 3.0 # Main spiral radius
        rc = rb/2 # Minor spiral radius
        r = [rb + rc*sin(ff*tt) for tt in t]
        V = [Point3(r[i]*cos(t[i]), r[i]*sin(t[i]), t[i]+rc*cos(ff*t[i])) for i in eachindex(t)]
        V = evenly_sample(V, nc)
        spline_order = 4
    end

    # Compute rotation minimizing frame     
    e3_0 = Vec3(0.0, 0.0, 1.0)
    e1, e2, e3 = rmf(V; spline_order=spline_order, e3_0= e3_0)

    # println(e2)
    ## Visualization
    fig = Figure(size=(1600, 900), fontsize=25)
    ax1 = AxisGeom(fig[1, 1], title="The RMF frame")

    lines!(ax1, V, color=:black, linewidth=2.0)

    hp1 = dirplot(ax1, V, e1; color=:red)
    hp2 = dirplot(ax1, V, e2; color=:green)
    hp3 = dirplot(ax1, V, e3; color=:blue)

    Legend(fig[1, 2], [hp1, hp2, hp3], ["e1", "e2", "e3"])
    screen = display(GLMakie.Screen(), fig)
end