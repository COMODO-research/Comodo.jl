using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using FileIO

GLMakie.closeall()

for testCase = 1:3
    if testCase == 1    
        fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_control_mesh.obj")            
    elseif testCase == 2
        fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_triangulated.obj")            
    elseif testCase == 3    
        fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_quadrangulated.obj")            
    end

    ## Loading a mesh
    F, V = import_obj_geom(fileName_mesh) #import_obj_geom(Float64, fileName_mesh)

    ## Visualize mesh
    TF = typeof(F)
    title_text = "OBJ import, face types: $TF"
    fig = Figure(size=(800, 800))

    ax1 = AxisGeom(fig[1, 1], title=title_text)
    hp11 = meshplot!(ax1, F, V, color=:white)

    screen = display(GLMakie.Screen(), fig)
    GLMakie.set_title!(screen, "testCase = $testCase")
end