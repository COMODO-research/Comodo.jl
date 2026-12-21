using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.GLMakie.Colors
using FileIO

#=
This demo shows the use of the `facenormal` function to obtain mesh face normal
directions. The demo shows visualisations for a triangular, quadrilateral, and 
a pentagonal mesh. 
=#

GLMakie.closeall()

fig = Figure(size=(1600,800))
for testCase=1:1:6
    if testCase==1
        F,V = icosahedron()
        titleString="triangles"        
    elseif testCase==2
        F,V = cube()
        titleString="quadrilaterals"        
    elseif testCase==3
        F,V = dodecahedron()
        titleString="pentagons"    
    elseif testCase==4
        F,V = dodecahedron()
        invert_faces!(F)
        titleString="inverted pentagons"   
    elseif testCase==5             
        fileName_mesh = joinpath(comododir(),"assets","stl","stanford_bunny_low.stl")
        M = load(fileName_mesh)
        F = tofaces(faces(M))
        V = topoints(GeometryBasics.coordinates(M))
        F,V,_,_ = mergevertices(F,V)
        titleString="Stanford bunny (triangulation)"   
    elseif testCase==6
        fileName_mesh = joinpath(comododir(),"assets","obj","spot_control_mesh.obj")
        F, V = import_obj_geom(fileName_mesh)
        # F1, V1 = cube(1.0)
        # F2, V2 = tetrahedron(1.0)
        # F = [F1; [f .+ length(V1) for f in F2]]
        # V = [V1; V2]
        titleString="Spot (Mixed mesh)"   
    end

    # Compute mesh face normals
    N = facenormal(F,V)    
    VN = simplexcenter(F,V)
    s = pointspacingmean(F, V)/2
    j, i = ind2sub([3, 2], testCase)
    ax1 = AxisGeom(fig[i, j], title = titleString)
    hp1 = meshplot!(ax1,F,V, color=(:white, 0.5), transparency=true)
    # hpa = arrows!(ax1,VN,N,color=:blue)  
    hpa = dirplot(ax1,VN,N; color=:blue,linewidth=2, scaleval=s, style=:from)
end

screen = display(GLMakie.Screen(), fig)