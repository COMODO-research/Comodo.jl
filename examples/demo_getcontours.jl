using Comodo
using Comodo.GeometryBasics
using Comodo.GLMakie
using Comodo.LinearAlgebra

GLMakie.closeall()
for testCase = 1:2
    if testCase==1
        x = range(-2.0, 2.0, 100)
        y = range(-2.0, 2.0, 100)
        z = Matrix{Float64}(undef, (100, 100))
        for (i, x) in enumerate(x)
            for (j, y) in enumerate(y)
                z[i, j] = sqrt(x^2 + y^2)      
            end
        end
        level = 1.5
    elseif testCase==2

        pixelSize = 0.15
        P = [Point{3, Float64}(0.0,  0.0, 0.0), 
             Point{3, Float64}(0.0, 10.0, 0.0), 
             Point{3, Float64}(0.0,  5.0, 0.0),
             Point{3, Float64}(5.0,  10.0, 0.0), 
             Point{3, Float64}(5.0,  0.0, 0.0)]
        E = [LineFace{Int}(1, 2), LineFace{Int}(3, 4), LineFace{Int}(3, 5)]     
        t = 0.5

        pMin = minp(P).-t
        pMax = maxp(P).+t
        padSize = 2.0*pixelSize

        numSteps_x = ceil(Int, (2.0*padSize + pMax[1]-pMin[1])/pixelSize)
        numSteps_y = ceil(Int, (2.0*padSize + pMax[2]-pMin[2])/pixelSize)

        x = range(pMin[1]-padSize, pMax[1]+padSize, numSteps_x)
        y = range(pMin[2]-padSize, pMax[2]+padSize, numSteps_y)

        z = fill(Inf, (numSteps_x, numSteps_y))
        for (i, x) in enumerate(x)
            for (j, y) in enumerate(y)
                d = Inf
                for p in P
                    d = min(d, sqrt((p[1]-x)^2 + (p[2]-y)^2)/t)
                end
                for e in E
                    l1 = Point{3, Float64}(P[e[1]][1], P[e[1]][2], 0.0)
                    l2 =  Point{3, Float64}(P[e[2]][1], P[e[2]][2], 0.0)
                    l = l2-l1
                    dl = norm(l)
                    nl = l./dl
                    dot_nl = nl[1]*(x-l1[1]) + nl[2]*(y-l1[2])
                    if dot_nl>=0.0 && dot_nl<=dl
                        n = normalizevector(cross(nl, Point{3, Float64}(0.0, 0.0, 1.0)))
                        dp = abs(n[1]*(x-l1[1]) + n[2]*(y-l1[2]))
                        d = min(d, dp/t)
                    end
                end
                z[i, j] = min(d, z[i, j])
            end
        end
        level = 1.0
    end

    ## Get contours    
    Pc = getcontours(z; level=level, x=x, y=y)

    ## Visualisation
    fig = Figure(size=(800, 800))
    ax1 = AxisGeom(fig[1, 1]; azimuth=-pi/2, elevation=pi/2)
    hp1 = heatmap!(ax1, x, y, z)
    for p in Pc
         lines!(ax1, p, linewidth=5, color=:black, depth_shift=-0.01f0)
    end
    screen = display(GLMakie.Screen(), fig)
end