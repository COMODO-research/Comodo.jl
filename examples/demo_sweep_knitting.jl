using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations
using Comodo.LinearAlgebra
using Comodo.BSplineKit
using Comodo.Statistics
GLMakie.closeall()


##
h = 4.0 # Loop height
a = 1.5 # Loop roundness
d = 1.0 # Curvature in z-direction
R = 2.3*7/20
n1 = 3 # Number of periods in width
n2 = 3 # Number of lines
np = 120*n1
ω = 6.0
nc = 15
ny = 4

function knit_curve(h, a, d, R, n1, n2, np)
    V_line = [Point{3, Float64}(t+a*sin(2.0*t), h*cos(t), d*cos(2*t)) for t in range(0.0, n1*2.0*pi, np)]
    V_line = evenly_sample(V_line, length(V_line))    
    L_line = curve_length(V_line)
    rad_L = (n1*2.0*pi)/L_line[end]
    s = h+0.5
    pointSpacing = mean(diff(L_line))
    np2 = ceil(Int, (pi*(s/2.0))/pointSpacing)
    V = Vector{Point{3, Float64}}()    
    if n2>1
        for i in 1:n2
            V_line_now = V_line .+ Point{3, Float64}(0.0, (i-1)*s, 0.0)
            if iseven(i)
                reverse!(V_line_now)
                if i==1 
                    append!(V, V_line_now[1:end-1])
                elseif i==n2
                    append!(V, V_line_now[2:end])
                else
                    append!(V, V_line_now[2:end-1])
                end                
            else
                if i==1 
                    append!(V, V_line_now[1:end-1])
                elseif i==n2
                    append!(V, V_line_now[2:end])
                else
                    append!(V, V_line_now[2:end-1])
                end
            end
            if i<n2
                if iseven(i)
                    tc = range(1.5*pi, pi/2.0, np2)
                else
                    tc = range(-pi/2.0, pi/2.0, np2)
                end
                for tc in tc
                    push!(V, V_line_now[end]+Point{3, Float64}(s/2.0*cos(tc), s/2.0*sin(tc)+s/2.0, 0.0))                    
                end                
            end
        end
    else 
        V = V_line
    end
    V = evenly_sample(V, length(V); spline_order=4)
    return V, rad_L
end

function yarn_curve(V, R, r, ϕ, ω, rad_L, e1, e2, e3)        
    θ(t) = ω*t + ϕ

    L = curve_length(V)    
    T = rad_L.*L    
    # T = range(0.0, tMax, length(V))
    Vn = deepcopy(V)
    for i in eachindex(Vn)        
        t = T[i]  
        # Q_twist = AngleAxis(ω*t + ϕ, e1[i][1], e1[i][2], e1[i][3])
        # e2r = Q_twist*deepcopy(e2[i])
        # Vn[i] = Vn[i] + r*e2r
        Vn[i] = Vn[i] + Point3(r*cos(θ(t))*e2[i]) + Point3(r*sin(θ(t))*e3[i])
    end
    return Vn
end
##

function createYarn(h, a, d, R, n1, n2, np, ω, nc, ny)
    V, rad_L = knit_curve(h, a, d, R, n1, n2, np)
    e1V, e2V, e3V = rmf(V; e3_0=Vec3(0.0, 0.0, 1.0), spline_order=4) 
    if ny>1
        β = π/ny
        Rs = R/(1+(1/sin(β)))# R/2.3 # 7/20
        r = Rs/sin(β) # 1/2
        FCT = Vector{QuadFace{Int}}()
        VCT = Vector{Point{3, Float64}}()
        CCT = Vector{Int}()
        VnT = Vector{Vector{Point{3, Float64}}}()
        @inbounds for k in 0:ny-1
            ϕ = k*(2*π/ny)       
            Vn = yarn_curve(V, R, r, ϕ, ω, rad_L, e1V, e2V, e3V)
            e1, e2, e3 = rmf(Vn; e3_0=Vec3(0.0, 0.0, 1.0), spline_order=4)

            Q = basis2rot(e1[1], e2[1], e3[1])

            tc = circlerange(nc; dir=:acw)
            Vc = [Point{3, Float64}(0.0, Rs*cos(t), Rs*sin(t)) for t in tc]
            Vc = [Vn[1]+Q*v for v in Vc] 

            FC, VC = sweep(Vn, Vc; twist_angle=0.0*pi)
            CC = repeat(1:length(Vn), inner=length(Vc))

            FC = [f.+length(VCT) for f in FC]
            append!(FCT, FC)
            append!(VCT, VC)
            append!(CCT, CC)
            push!(VnT, Vn)
        end
    else
        Q = basis2rot(e1V[1], e2V[1], e3V[1])
        tc = circlerange(nc; dir=:acw)
        Vc = [Point{3, Float64}(0.0, R*cos(t), R*sin(t)) for t in tc]
        Vc = [V[1]+Q*v for v in Vc] 
        FCT, VCT = sweep(V, Vc; twist_angle=0.0*pi)
        CCT = repeat(1:length(V), inner=length(Vc))
    end
    return FCT, VCT, CCT
end

##

FCT, VCT, CCT = createYarn(h, a, d, R, n1, n2, np, ω, nc, ny)

#  FC, VC = sweep(V, Vc; twist_angle=0.0*pi)
#  CC = repeat(1:length(V), inner=length(Vc))
## Visualization
fig = Figure(size=(1600,900))
# ax1 = AxisGeom(fig[1, 1], title = "Swept surface and RMF")
# hp11 = lines!(ax1, V, linewidth = 4, color = :black)

# for Vn in VnT
#     # lines!(ax1, Vn, linewidth = 2, color = :black)
# end

# hp1 = dirplot(ax1, V, e1V; color=:red)
# hp2 = dirplot(ax1, V, e2V; color=:green)
# hp3 = dirplot(ax1, V, e3V; color=:blue)
# # hp13 = meshplot!(ax1, FC, VC, color=:white, alpha=0.5, strokewidth=0.0, transparency=true)

ax1 = AxisGeom(fig[1, 1], title = "Swept surface")
hp1 = meshplot!(ax1, FCT, VCT, color=CCT, strokewidth=0.1)


stepRange = range(0.0, 6.0, 100)
hSlider1 = Slider(fig[2, :], range = stepRange, startvalue = ω, linewidth=30)
on(hSlider1.value) do ω     
    n1 = hSlider2.value[]
    n2 = hSlider3.value[]
    ny = hSlider4.value[]
    np = 200*n1

    FCT, VCT, CCT = createYarn(h, a, d, R, n1, n2, np, ω, nc, ny)
    
    hp1[1] = GeometryBasics.Mesh(VCT, FCT)
    hp1.color = CCT
end

stepRange = 1:1:6
hSlider2 = Slider(fig[3, :], range = stepRange, startvalue = n1, linewidth=30)
on(hSlider2.value) do n1
    ω = hSlider1.value[]
    n2 = hSlider3.value[]
    ny = hSlider4.value[]
    np = 200*n1

    FCT, VCT, CCT = createYarn(h, a, d, R, n1, n2, np, ω, nc, ny)

    hp1[1] = GeometryBasics.Mesh(VCT, FCT)
    hp1.color = CCT
end

stepRange = 1:1:6
hSlider3 = Slider(fig[4, :], range = stepRange, startvalue = n2, linewidth=30)
on(hSlider3.value) do n2
    ω = hSlider1.value[]
    n1 = hSlider2.value[]
    ny = hSlider4.value[]
    np = 200*n1

    FCT, VCT, CCT = createYarn(h, a, d, R, n1, n2, np, ω, nc, ny)

    hp1[1] = GeometryBasics.Mesh(VCT, FCT)
    hp1.color = CCT
end

stepRange = 1:1:4
hSlider4 = Slider(fig[5, :], range = stepRange, startvalue = ny, linewidth=30)
on(hSlider4.value) do ny
    ω = hSlider1.value[]
    n1 = hSlider2.value[]
    n2 = hSlider3.value[]
    np = 200*n1

    FCT, VCT, CCT = createYarn(h, a, d, R, n1, n2, np, ω, nc, ny)

    hp1[1] = GeometryBasics.Mesh(VCT, FCT)
    hp1.color = CCT
end

hidedecorations!(ax1)
hidespines!(ax1)
screen = display(GLMakie.Screen(), fig)
