using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations
using Comodo.GLMakie.Colors
using Comodo.Statistics
using Comodo.LinearAlgebra
using FileIO

# This demo uses the following non-registered packages 
using Geogram # https://github.com/COMODO-research/geogram.jl
using BodyParts3D # https://github.com/Kevin-Mattheus-Moerman/BodyParts3D.git

##


##
function boneplate(E, P, R, Rh, T; pointSpacing=1.0, pixelSize = pointSpacing/2.0)
    pMin = minp(P).-maximum(R)
    pMax = maxp(P).+maximum(R)
    padSize = 2.0*pixelSize

    numSteps_x = ceil(Int, (2.0*padSize + pMax[1]-pMin[1])/pixelSize)
    numSteps_y = ceil(Int, (2.0*padSize + pMax[2]-pMin[2])/pixelSize)

    x = range(pMin[1]-padSize, pMax[1]+padSize, numSteps_x)
    y = range(pMin[2]-padSize, pMax[2]+padSize, numSteps_y)

    z = fill(Inf, (numSteps_x, numSteps_y))
    for (i, x) in enumerate(x)
        for (j, y) in enumerate(y)
            d = Inf
            for (r, p) in zip(R, P)
                d = min(d, sqrt((p[1]-x)^2 + (p[2]-y)^2)/r)
            end
            z[i, j] = min(d, z[i, j])
        end
    end

    for (i, x) in enumerate(x)
        for (j, y) in enumerate(y)
            d = Inf
            for (t, e) in zip(T, E)
                l1 = Point{3, Float64}(P[e[1]][1], P[e[1]][2], 0.0)
                l2 =  Point{3, Float64}(P[e[2]][1], P[e[2]][2], 0.0)
                l = l2-l1
                dl = norm(l)
                nl = l./dl
                dot_nl = nl[1]*(x-l1[1]) + nl[2]*(y-l1[2])
                if dot_nl>=0.0 && dot_nl<=dl
                    n = normalize(cross(nl, Point{3, Float64}(0.0, 0.0, 1.0)))
                    dp = abs(n[1]*(x-l1[1]) + n[2]*(y-l1[2]))
                    d = min(d, dp/t)
                end
            end
            z[i, j] = min(d, z[i, j])
        end
    end

    Vc = getcontours(z; level=1.0, x=x, y=y)[1]

    # Check curve orientation
    N = edgecrossproduct(Vc)
    if N[3]<0.0
        reverse!(Vc)
    end
    
    Pc = [Vc]
    for (r, p) in zip(Rh, P)
        push!(Pc, circlepoints(r, 25).+p)
    end

    for (i, p) in enumerate(Pc)
        Pc[i] = evenly_space(p, pointSpacing)
    end

    regionDef = [collect(1:length(Pc))]
    pointSpacings = [pointSpacing]
    F, V, _ = regiontrimesh(Pc, regionDef, pointSpacings)

    return F, V, Pc
end

##

pointSpacing = 1.0

cBone = RGBf(0.89, 0.855, 0.788)
cBoneA = RGBA(0.89, 0.855, 0.788, 0.25)
cPurple = RGBf(1.0, 0.30196078431372547, 0.023529411764705882)

# Loading meshes (these are from the )
pathName = joinpath(bp3ddir(), "stl") 
fileNames = ["FMA52734.stl", # Frontal bone
            "FMA52735.stl", # Occipital bone
            "FMA52736.stl", # Sphenoid bone
            "FMA52738.stl", # Right temporal bone
            "FMA52739.stl", # Left temporal bone
            "FMA52788.stl", # Right parietal bone
            "FMA52789.stl", # Left parietal bone
            "FMA52892.stl", # Right zygomatic bone
            "FMA52893.stl", # Left zygomatic bone
            "FMA53645.stl", # Right lacrimal bone
            "FMA53646.stl", # Left lacrimal bone
            "FMA53647.stl", # Right nasal bone
            "FMA53648.stl", # Left nasal bone
            "FMA53649.stl", # Right maxilla
            "FMA53650.stl", # Left maxilla
            "FMA53655.stl", # Right palatine bone
            "FMA53656.stl", # Left palatine bone
            "FMA54737.stl", # Right inferior nasal concha
            "FMA54738.stl", # Left inferior nasal concha
            "FMA52748.stl", # Mandible
            "FMA55680.stl", # Right upper lateral incisor tooth
            "FMA55681.stl", # Right upper central incisor tooth
            "FMA55682.stl", # Left upper central incisor tooth
            "FMA55683.stl", # Left upper lateral incisor tooth
            "FMA55686.stl", # Right lower canine tooth
            "FMA55687.stl", # Left lower canine tooth
            "FMA55688.stl", # Right second upper premolar tooth
            "FMA55689.stl", # Right first upper premolar tooth
            "FMA55690.stl", # Left first upper premolar tooth
            "FMA55691.stl", # Left second upper premolar tooth
            "FMA55692.stl", # Left second lower premolar tooth
            "FMA55693.stl", # Left first lower premolar tooth
            "FMA55694.stl", # Right first lower premolar tooth
            "FMA55695.stl", # Right second lower premolar tooth
            "FMA55697.stl", # Right second upper molar tooth
            "FMA55698.stl", # Right first upper molar tooth
            "FMA55699.stl", # Left first upper molar tooth
            "FMA55700.stl", # Left second upper molar tooth 
            "FMA55703.stl", # Left second lower molar tooth
            "FMA55704.stl", # Left first lower molar tooth
            "FMA55705.stl", # Right first lower molar tooth
            "FMA55706.stl", # Right second lower molar tooth
            "FMA55798.stl", # Right upper canine tooth
            "FMA55799.stl", # Left upper canine tooth
            "FMA57140.stl", # Right lower lateral incisor tooth
            "FMA57141.stl", # Left lower lateral incisor tooth
            "FMA57142.stl", # Right lower central incisor tooth
            "FMA57143.stl", # Left lower central incisor tooth
             ] 

function getModels(pathName::String, fileNames::Vector{String})
    FM = Vector{Vector{TriangleFace{Int}}}(undef, length(fileNames))
    VM = Vector{Vector{Point{3, Float64}}}(undef, length(fileNames))
    for (i, fileName) in enumerate(fileNames)
        M = load(joinpath(pathName, fileName))
        F = tofaces(faces(M))
        V = topoints(Comodo.GLMakie.coordinates(M))
        F, V, _, _ = mergevertices(F, V)
        # numPoints = spacing2numvertices(F, V, pointSpacing)
        # F, V = ggremesh(F, V; nb_pts=numPoints)
        FM[i] = F
        VM[i] = V
    end
    F, V, C = joingeom(FM, VM)

    return F, V, C 
end

F, V, C = getModels(pathName, fileNames)
N = facenormal(F, V)
nz = Vec{3, Float64}(0.0, 0.0, 1.0)

## Visualization
GLMakie.closeall()
cmap = Makie.Categorical(:Spectral)
p1 = mean(V)

fig = Figure(size = (1200, 800))
ax1 = AxisGeom(fig[1, 1], perspectiveness = 0.0)
hp1 = meshplot!(ax1, F, V; color=cBone, strokewidth=0.1)
hp3 = scatter!(ax1, [p1], markersize=15, color=:blue, depth_shift=-0.01f0, visible=false)

# ax2 = AxisGeom(fig[1, 2], perspectiveness = 0.0, limits=(-100, 100, -100, 100, -10, 10))
# hp4 = scatter!(ax2, [p1], markersize=10, color=:green, depth_shift=-0.01f0)

screen = display(GLMakie.Screen(), fig)

## 

global plateMode = "L"  

global V_rays = Vector{Point{3, Float64}}()

global P_clicks = Vector{Point{3, Float64}}()
on(events(fig).keyboardbutton) do event
    if event.action == Keyboard.press || event.action == Keyboard.repeat                
        if event.key == Keyboard.c                
            ray_dir = Makie.transform(inv(ax1.scene.transformation.model[]), Makie.ray_at_cursor(ax1.scene))

            v_ray = normalize(Point{3, Float64}(ray_dir.direction))
            v_ori = Point{3, Float64}(ray_dir.origin)

            v_eye = normalize(Point{3, Float64}(Makie.transform(inv(ax1.scene.transformation.model[]), ax1.scene.camera.eyeposition[])))

            d = dot(v_eye, v_ray)
            v_ori = (v_ori +d*v_ray)
            if dot(v_eye, v_ray)>0
                v_ray = -v_ray
            end

            P, indIntersect, T, det_vals, B = ray_triangle_intersect(F,V,v_ori,v_ray; rayType = :ray, triSide = 1)

            if !isempty(P)
                _, indMin = findmin(T)
                P_bang = P[indMin]
                push!(P_clicks, P_bang)
                push!(V_rays, v_ray)
                hp3[1] = P_clicks
                hp3.visible = true
            end 
        elseif event.key == Keyboard.space   
            m = length(P_clicks)
            if plateMode == "L"
                E = [LineFace{Int}(i, i+1) for i in 1:m-1]     
            elseif plateMode == "Y"
                E = [LineFace{Int}(1, 2), LineFace{Int}(1, 3), LineFace{Int}(1, 4)]  
            elseif plateMode == "X"  
                E = [LineFace{Int}(1, 2), LineFace{Int}(1, 3), LineFace{Int}(1, 4), LineFace{Int}(1, 5)] 
            elseif plateMode == "0"  
                E = [LineFace{Int}(i, mod1(i+1,m)) for i in 1:m] 
            end

            R = fill(3.0, m)
            Rh = fill(1.5, m)
            T = fill(1.5, length(E))
            pointSpacing = 1.5

            v_ray = mean(V_rays)

            Q = rotation_between(nz, v_ray)
            P_clicks_r = [Q'*(p-P_clicks[1]) for p in P_clicks]

            Fp, Vp, Pc = boneplate(E, P_clicks_r, R, Rh, T; pointSpacing=pointSpacing, pixelSize = pointSpacing/2.0)
            Vp = [(Q*v)+P_clicks[1] for v in Vp]
            # hp4[1] = Pc[1]

            for (i, v) in enumerate(Vp)
                P, indIntersect, T, det_vals, B = ray_triangle_intersect(F,V,v,v_ray; rayType = :ray, triSide = 1)
                if !isempty(P)
                    tMin, indMin = findmin(T)
                    Vp[i] = P[indMin] - 0.1*v_ray                              
                end
            end
            
            # Ep, Vp = extrudefaces(Fp,Vp; extent=2.0, direction=:negative, num_steps=3)
            # FEp = element2faces(Ep)
            # Fq = FEp[2]
            # indBoundary = boundaryfaceindices(Fq)
            # Ft = quad2tri(Fq[indBoundary], Vp)
            # F_smooth = [FEp[1]; Ft]
            # indUnused = unused_indices(F_smooth, Vp)
            # Eb = boundaryedges(F_smooth)
            # indConstrain = [indUnused; elements2indices(Eb)]
            # Vps = smoothmesh_hc(F_smooth, Vp, 5; constrained_points = indConstrain)

            meshplot!(ax1, Fp, Vp; color=(:blue, 0.5), strokewidth= 0.25, depth_shift=-0.01f0, stroke_depth_shift=-0.01f0, transparency=true)
            # meshplot!(ax1, FEp[1], Vps; color=:blue, strokewidth= 0.5)
            # meshplot!(ax1, FEp[2], Vps; color=:blue, strokewidth= 0.5)
            # meshplot!(ax1, F_smooth, Vps; color=:blue, strokewidth= 0.5)

            global V_rays = Vector{Point{3, Float64}}()
            global P_clicks = Vector{Point{3, Float64}}()
        elseif event.key == Keyboard.l
            global plateMode = "L"
        elseif event.key == Keyboard.y
            global plateMode = "Y"
        elseif event.key == Keyboard.x
            global plateMode = "X"
        elseif event.key == Keyboard.o
            global plateMode = "0"
        end
    end
end


