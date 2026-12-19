using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using Comodo.Rotations
using Comodo.LinearAlgebra
using Comodo.Statistics
using Comodo.StaticArrays
using FileIO

GLMakie.closeall()

##

for testCase = 1:8
    if testCase==1 # Cube 
        # Mirtich et al. cube quadrilateral faces 
        F, V = cube(20*(3/(2*sqrt(3))))
        title_string = "Cube"
    elseif testCase==2 # Cube 
        # Mirtich et al. cube triangular faces 
        F, V = cube(20*(3/(2*sqrt(3))))
        F = quad2tri(F, V)
        title_string = "Cube"
    elseif testCase==3 # tetrahedron
        # Mirtich et al. tetrahedron example
        V = [Point3(0.0, 0.0, 0.0), 
            Point3(5.0, 0.0, 0.0), 
            Point3(0.0, 4.0, 0.0), 
            Point3(0.0, 0.0, 3.0), ]
        F = [TriangleFace{Int}(3, 2, 1), 
            TriangleFace{Int}(1, 2, 4), 
            TriangleFace{Int}(2, 3, 4), 
            TriangleFace{Int}(3, 1, 4)]        

            # F, V = subtri(F, V, 3)
        # p_shift = Point3(-225.6, 237.0, -242.0)
        # V = [v+p_shift for v in V]
    elseif testCase==4 # unit sphere triangulation        
        r = 1.0 # radius
        n = 5 # Number of refinement iterations
        F, V = geosphere(n, r)
    elseif testCase==5 # unit sphere quadrangulation 
        r = 1.0 # radius
        pointSpacing = r/25.0 # Point spacing
        F, V = quadsphere(r, pointSpacing) 
    elseif testCase==6 # unit sphere Buckminster-Fuller dome
        r = 1.0 # radius
        n = 5 # Number of refinement iterations
        F, V = geosphere(n, r)
        F, V = meshdual(F, V)
        V = [v./norm(v) for v in V]
    elseif testCase==7 
        fileName_mesh = joinpath(comododir(),"assets","stl","femur.stl")
        M = load(fileName_mesh)

        # Obtain mesh faces and vertices
        F = [TriangleFace{Int}(f) for f in faces(M)]
        V = GeometryBasics.coordinates(M)

        # Merge vertices 
        F, V = mergevertices(F, V) 
    elseif testCase==8 
        fileName_mesh = joinpath(comododir(),"assets","stl","femur.stl")
        M = load(fileName_mesh)

        # Obtain mesh faces and vertices
        F = [TriangleFace{Int}(f) for f in faces(M)]
        V = GeometryBasics.coordinates(M)

        # Merge vertices 
        F, V = mergevertices(F, V) 
        F, V = meshdual(F, V)
    end

    p_shift = Point3(-25.6, 37.0, -42.0)
    V = [v+p_shift for v in V]
    
    ## Compute mass properties 
    r, mass, T0, T1, T2, TP, J =  surface_mass_properties(F,V)

    ## Compute eigen directions for visualisation 
    function tol_map(A::AbstractMatrix{T}; tol_order=nothing) where T<:Real         
        if isnothing(tol_order)
            tol_order = mag(norm(A))
        end
        tol_level = 10^tol_order * eps(T)*norm(A)
        return map(x -> abs(x) < tol_level ? zero(T) : x, A) 
    end

    v, Q = eigen(Symmetric(tol_map(J)))
    
    ## Visualisation
    s = norm(maxp(V)-minp(V))/2.0
    fig = Figure(size = (1200,800))
    ax = AxisGeom(fig[1, 1])
    hp1 = meshplot!(ax, F,  V, color=(:white, 0.25), transparency=true, strokewidth=0.25)
    # normalplot(ax, F,  Vs)
    hp2 = scatter!(ax, r, color=:red, markersize=25)   
    dirplot(ax, r, Point3(Q[:,1]), scaleval=s, color=:red)
    dirplot(ax, r, Point3(Q[:,2]), scaleval=s, color=:green)
    dirplot(ax, r, Point3(Q[:,3]), scaleval=s, color=:blue)
    screen = display(GLMakie.Screen(), fig)
end