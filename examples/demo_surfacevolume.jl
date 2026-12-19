using Comodo
using Comodo.GLMakie
using Comodo.GeometryBasics
using FileIO

for testCase = 1:5
    if testCase == 1 # Triangulated sphere
        r = 1
        nSub = 5
        F, V = geosphere(nSub, r)
        V = [v + Point3(100.0, 50.0, -30.0) for v in V] # Arbitrary offset
        println("Theoretical volume: " * string(4/3*pi*r^3))
    elseif testCase == 2 # quad sphere 
        r = 1.0
        pointSpacing = r/20.0
        F, V = quadsphere(r, pointSpacing)
        println("Theoretical volume: " * string(4/3*pi*r^3))
    elseif testCase == 3 # quad cube
        r = 2*sqrt(3)/2
        F, V = cube(r)
        println("Theoretical volume: " * string((2*(r ./ (sqrt(3))))^3))
    elseif testCase == 4 # triangulated cube
        r = 2*sqrt(3)/2
        F, V = cube(r)
        F = quad2tri(F, V; convert_method=:angle)
        println("Theoretical volume: " * string((2*(r ./ (sqrt(3))))^3))
    elseif testCase == 5 # Merged STL for single object
        # Loading a mesh
        fileName_mesh = joinpath(comododir(), "assets", "stl", "stanford_bunny_low.stl")
        M = load(fileName_mesh)

        # Obtain mesh faces and vertices
        F = tofaces(faces(M))
        V = topoints(GeometryBasics.coordinates(M))
        F, V, _ = mergevertices(F, V)
    end

    vol = surfacevolume(F, V)

    println("Computed volume: " * string(vol))
    println("--------------------------------------")
end