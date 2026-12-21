using Test, FileIO, Comodo
using Comodo.GeometryBasics
using Comodo.Statistics
using Comodo.LinearAlgebra
using Comodo.GLMakie
using Comodo.Rotations
using Comodo.BSplineKit
using Comodo.Distributions
using Pkg

@testset "comododir" verbose = true begin
    f = comododir()
    @test any(contains.(readdir(f), "src"))
    @test any(contains.(readdir(f), "assets"))
    @test any(contains.(readdir(f), "test"))
end

@testset "slidercontrol" verbose = true begin
    r = range(-2, 2, 10)
    startvalue = r[1]
    fig = Figure(size=(800, 800))
    ax1 = Axis3(fig[1, 1])
    hSlider = Slider(fig[2, 1], range=r, startvalue=startvalue, linewidth=30)
    fig

    slidercontrol(hSlider, ax1)

    @test hSlider.selected_index[] == 1 # Test that slidercontrol did not alter index
end

@testset "slider2anim" verbose = true begin
    r = range(-2, 2, 10)
    startvalue = r[1]
    fig = Figure(size=(800, 800))
    ax1 = Axis3(fig[1, 1])
    hSlider = Slider(fig[2, 1], range=r, startvalue=startvalue, linewidth=30)
    fig

    fileName = comododir()*"/assets/temp_anim1.mp4"
    slider2anim(fig, hSlider, fileName; backforth=true, duration=2)
    @test isfile(fileName) # File exists 
    rm(fileName) # Clean up

    fileName = comododir()*"/assets/temp_anim2.mp4"
    slider2anim(fig, hSlider, fileName; backforth=false, duration=pi)
    @test isfile(fileName) # File exists 
    rm(fileName) # Clean up

    fileName = comododir()*"/assets/temp_anim3.gif"
    slider2anim(fig, hSlider, fileName; backforth=false, duration=1.0)
    @test isfile(fileName) # File exists 
    rm(fileName) # Clean up
end

@testset "elements2indices" verbose = true begin
    @testset "Tri. faces" begin
        F = Vector{TriangleFace{Int}}(undef, 3)
        F[1] = TriangleFace{Int}(9, 4, 1)
        F[2] = TriangleFace{Int}(1, 5, 9)
        F[3] = TriangleFace{Int}(1, 8, 5)
        result = elements2indices(F)
        @test sort(result) == sort([1, 4, 5, 8, 9])
        @test empty(result) == elements2indices(empty(F))
    end

    @testset "Quad. faces" begin
        F = Vector{QuadFace{Int}}(undef, 6)
        F[1] = QuadFace{Int}(1, 2, 3, 4)
        F[2] = QuadFace{Int}(8, 7, 6, 5)
        F[3] = QuadFace{Int}(5, 6, 2, 1)
        F[4] = QuadFace{Int}(6, 7, 3, 2)
        F[5] = QuadFace{Int}(7, 8, 4, 3)
        F[6] = QuadFace{Int}(8, 5, 1, 4)
        result = elements2indices(F)
        @test sort(result) == sort([1, 2, 3, 4, 5, 6, 7, 8])
        @test empty(result) == elements2indices(empty(F))
    end
end

@testset "gridpoints" verbose = true begin
    @testset "using ranges" begin
        # Define ranges of different types
        a = 1:2
        b = 1:1:2
        c = range(0, 0.75, 3)
        V = gridpoints(a, b, c)

        @test V == Point3{Float64}[[1.0, 1.0, 0.0], [2.0, 1.0, 0.0],
            [1.0, 2.0, 0.0], [2.0, 2.0, 0.0], [1.0, 1.0, 0.375],
            [2.0, 1.0, 0.375], [1.0, 2.0, 0.375], [2.0, 2.0, 0.375],
            [1.0, 1.0, 0.75], [2.0, 1.0, 0.75], [1.0, 2.0, 0.75], [2.0, 2.0, 0.75]]

        @inferred V[1]
        @test typeof(V) <: AbstractVector{Point3{Float64}}
    end

    @testset "with 1 vector" begin
        a = Float64[1, 2, 3]

        expected = Point3{Float64}[[1.0, 1.0, 1.0], [2.0, 1.0, 1.0],
            [3.0, 1.0, 1.0], [1.0, 2.0, 1.0], [2.0, 2.0, 1.0], [3.0, 2.0, 1.0],
            [1.0, 3.0, 1.0], [2.0, 3.0, 1.0], [3.0, 3.0, 1.0], [1.0, 1.0, 2.0],
            [2.0, 1.0, 2.0], [3.0, 1.0, 2.0], [1.0, 2.0, 2.0], [2.0, 2.0, 2.0],
            [3.0, 2.0, 2.0], [1.0, 3.0, 2.0], [2.0, 3.0, 2.0], [3.0, 3.0, 2.0],
            [1.0, 1.0, 3.0], [2.0, 1.0, 3.0], [3.0, 1.0, 3.0], [1.0, 2.0, 3.0],
            [2.0, 2.0, 3.0], [3.0, 2.0, 3.0], [1.0, 3.0, 3.0], [2.0, 3.0, 3.0],
            [3.0, 3.0, 3.0]]

        result = gridpoints(a)

        @test result == expected
    end

    @testset "with 2 vectors" begin
        a = Float64[1, 2, 3]
        b = Float64[2, 3, 5]

        expected = Point3{Float64}[[1.0, 2.0, 1.0], [2.0, 2.0, 1.0],
            [3.0, 2.0, 1.0], [1.0, 3.0, 1.0], [2.0, 3.0, 1.0], [3.0, 3.0, 1.0],
            [1.0, 5.0, 1.0], [2.0, 5.0, 1.0], [3.0, 5.0, 1.0], [1.0, 2.0, 2.0],
            [2.0, 2.0, 2.0], [3.0, 2.0, 2.0], [1.0, 3.0, 2.0], [2.0, 3.0, 2.0],
            [3.0, 3.0, 2.0], [1.0, 5.0, 2.0], [2.0, 5.0, 2.0], [3.0, 5.0, 2.0],
            [1.0, 2.0, 3.0], [2.0, 2.0, 3.0], [3.0, 2.0, 3.0], [1.0, 3.0, 3.0],
            [2.0, 3.0, 3.0], [3.0, 3.0, 3.0], [1.0, 5.0, 3.0], [2.0, 5.0, 3.0],
            [3.0, 5.0, 3.0]]

        result = gridpoints(a, b)

        @test result == expected
    end

    @testset "with 3 vectors" begin
        a = Float64[1, 2, 3]
        b = Float64[2, 3, 5]
        c = Float64[5, 6, 4]

        expected = Point3{Float64}[[1.0, 2.0, 5.0], [2.0, 2.0, 5.0],
            [3.0, 2.0, 5.0], [1.0, 3.0, 5.0], [2.0, 3.0, 5.0], [3.0, 3.0, 5.0],
            [1.0, 5.0, 5.0], [2.0, 5.0, 5.0], [3.0, 5.0, 5.0], [1.0, 2.0, 6.0],
            [2.0, 2.0, 6.0], [3.0, 2.0, 6.0], [1.0, 3.0, 6.0], [2.0, 3.0, 6.0],
            [3.0, 3.0, 6.0], [1.0, 5.0, 6.0], [2.0, 5.0, 6.0], [3.0, 5.0, 6.0],
            [1.0, 2.0, 4.0], [2.0, 2.0, 4.0], [3.0, 2.0, 4.0], [1.0, 3.0, 4.0],
            [2.0, 3.0, 4.0], [3.0, 3.0, 4.0], [1.0, 5.0, 4.0], [2.0, 5.0, 4.0],
            [3.0, 5.0, 4.0]]

        result = gridpoints(a, b, c)

        @test result == expected
    end

    @testset "Equality of several results" begin
        a = Float64[1, 2, 3]

        result1 = gridpoints(a)
        result2 = gridpoints(a, a)
        result3 = gridpoints(a, a, a)

        @test allequal([result1, result2, result3])
    end

    @testset "Empty input" begin
        a = Float64[]
        result = gridpoints(a)
        @test result == Point3{Float64}[]
    end
end

@testset "gridpoints_equilateral" verbose = true begin
    eps_level = 1e-4

    @testset "Vectors, non-rectangular, forced" begin
        xSpan = [-3, 3]
        ySpan = [-2, 2]
        pointSpacing = 0.5
        V = gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(false), rectangular=Val(false), force_equilateral=Val(true))
        @inferred gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(false), rectangular=Val(false), force_equilateral=Val(true))
        ind = round.(Int, range(1, length(V), 10))

        @test isa(V, Vector{Point{3,Float64}})
        @test isapprox(V[ind], Point3{Float64}[[-3.125, -2.0, 0.0],
            [-2.375, -1.5669872981077808, 0.0], [-1.625, -1.1339745962155614, 0.0],
            [-0.875, -0.700961894323342, 0.0], [-0.625, -0.2679491924311228, 0.0],
            [0.625, 0.16506350946109638, 0.0], [0.875, 0.598076211353316, 0.0],
            [1.625, 1.0310889132455352, 0.0], [2.375, 1.4641016151377544, 0.0],
            [3.125, 1.8971143170299736, 0.0]], atol=eps_level)
        x = [v[1] for v in V]
        @test isapprox(minimum(x), xSpan[1] - pointSpacing/4, atol=eps_level)
        @test isapprox(maximum(x), xSpan[2] + pointSpacing/4, atol=eps_level)
    end

    @testset "Vectors, rectangular, not forced" begin
        xSpan = [-3, 3]
        ySpan = [-2, 2]
        pointSpacing = 0.5
        V = gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(false), rectangular=Val(true), force_equilateral=Val(false))
        @inferred gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(false), rectangular=Val(true), force_equilateral=Val(false))
        ind = round.(Int, range(1, length(V), 10))

        @test isa(V, Vector{Point{3,Float64}})
        @test isapprox(V[ind], Point{3,Float64}[[-3.0, -2.0, 0.0], [-1.375, -1.6, 0.0], [-0.125, -1.2, 0.0], [1.125, -0.8, 0.0], [2.375, -0.4, 0.0], [-2.625, 0.4, 0.0], [-0.875, 0.8, 0.0], [-0.125, 1.2, 0.0], [1.625, 1.6, 0.0], [3.0, 2.0, 0.0]], atol=eps_level)
        @test isapprox(minp(V), [xSpan[1], ySpan[1], 0.0], atol=eps_level)
        @test isapprox(maxp(V), [xSpan[2], ySpan[2], 0.0], atol=eps_level)
    end

    @testset "Tuples, rectangular" begin
        xSpan = (-3, 3)
        ySpan = (-2, 2)
        pointSpacing = 1
        V = gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(false), rectangular=Val(true), force_equilateral=Val(true))
        @inferred gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(false), rectangular=Val(true), force_equilateral=Val(true))
        ind = round.(Int, range(1, length(V), 10))

        @test isa(V, Vector{Point{3,Float64}})
        @test isapprox(V[ind], Point3{Float64}[[-3.0, -2.0, 0.0], [0.75, -2.0, 0.0],
            [-1.75, -1.1339745962155614, 0.0], [1.25, -1.1339745962155614, 0.0],
            [-2.25, -0.2679491924311228, 0.0], [1.75, -0.2679491924311228, 0.0],
            [-0.75, 0.598076211353316, 0.0], [2.25, 0.598076211353316, 0.0],
            [-1.25, 1.4641016151377544, 0.0], [3.0, 1.4641016151377544, 0.0]], atol=eps_level)

        x = [v[1] for v in V]
        @test isapprox(minimum(x), xSpan[1], atol=eps_level)
        @test isapprox(maximum(x), xSpan[2], atol=eps_level)
    end

    @testset "Return faces" begin
        xSpan = (-3, 3)
        ySpan = (-2, 2)
        pointSpacing = 1
        F, V = gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(true), rectangular=Val(true), force_equilateral=Val(true))
        @inferred gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(true), rectangular=Val(true), force_equilateral=Val(true))
        ind = round.(Int, range(1, length(V), 10))
        indF = round.(Int, range(1, length(F), 10))

        @test isa(F, Vector{TriangleFace{Int}})
        @test F[indF] == TriangleFace{Int}[TriangleFace(1, 2, 8),
            TriangleFace(16, 23, 22), TriangleFace(9, 10, 17), TriangleFace(3, 4, 10),
            TriangleFace(18, 25, 24), TriangleFace(11, 12, 19), TriangleFace(33, 32, 25),
            TriangleFace(20, 27, 26), TriangleFace(13, 14, 21), TriangleFace(35, 34, 27)]

        @test isa(V, Vector{Point{3,Float64}})
        @test isapprox(V[ind], Point3{Float64}[[-3.0, -2.0, 0.0], [0.75, -2.0, 0.0],
            [-1.75, -1.1339745962155614, 0.0], [1.25, -1.1339745962155614, 0.0],
            [-2.25, -0.2679491924311228, 0.0], [1.75, -0.2679491924311228, 0.0],
            [-0.75, 0.598076211353316, 0.0], [2.25, 0.598076211353316, 0.0],
            [-1.25, 1.4641016151377544, 0.0], [3.0, 1.4641016151377544, 0.0]], atol=eps_level)

        x = [v[1] for v in V]
        @test isapprox(minimum(x), xSpan[1], atol=eps_level)
        @test isapprox(maximum(x), xSpan[2], atol=eps_level)
    end

    @testset "Return boundary edges" begin
        xSpan = (-3, 3)
        ySpan = (-2, 2)
        pointSpacing = 1
        F, V, Eb, Cb = gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(true), rectangular=Val(true), return_boundary_edges=Val(true))
        @test Eb isa Vector{LineFace{Int}}
        @test Cb isa Vector{Int}
        @test length(Cb) == length(Eb)
        # Test for warning
        @test_logs (:warn, "Edge request ignored as only points requested.") gridpoints_equilateral(xSpan, ySpan, pointSpacing; return_faces=Val(false), rectangular=Val(true), return_boundary_edges=Val(true))
    end
end

@testset "interp_biharmonic_spline" verbose = true begin
    eps_level = 1e-4

    @testset "Ranged input" begin
        x = range(0, 2, 12)
        y = range(0, 2, 12)
        xi = range(0.5, 1.5, 5)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:linear, pad_data=:linear)
        true_result = [0.5003539222091904, 0.7500704989328162, 1.0002266142134255,
            1.250045599106698, 1.4999641453937436]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "Errors" begin
        x = range(0, 2, 12)
        y = range(0, 2, 12)
        xi = range(0.5, 1.5, 5)
        @test_throws Exception interp_biharmonic_spline(x, y, xi; extrapolate_method=:wrong)
        @test_throws Exception interp_biharmonic_spline(x, y, xi; extrapolate_method=:linear, pad_data=:wrong)
    end

    @testset "linear interp only / linear" begin
        x = Float64[0.0, 1.0, 2.0, 3.0]
        y = Float64[0.0, 1.0, 0.0, 1.0]
        xi = range(0.5, 2.5, 5)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:linear)
        true_result = [0.650942317501349, 0.9999999999999994, 0.501564606542732,
            -3.0531133177191805e-16, 0.3537866863312682]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "linear interp only / linear" begin
        x = Float64[0.0, 1.0, 2.0, 3.0]
        y = Float64[0.0, 1.0, 0.0, 1.0]
        xi = range(0.5, 2.5, 5)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:constant)
        true_result = [0.650942317501349, 0.9999999999999994, 0.501564606542732,
            -3.0531133177191805e-16, 0.3537866863312682]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "linear / linear" begin
        x = Float64[0.0, 1.0, 2.0, 3.0]
        y = Float64[0.0, 1.0, 0.0, 1.0]
        xi = range(-0.5, 3.5, 9)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:linear, pad_data=:linear)
        true_result = [-0.5, -2.220446049250313e-16, 0.650942317501349,
            0.9999999999999994, 0.501564606542732,
            -2.983724378680108e-16, 0.3537866863312682,
            0.9999999999999997, 1.5]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "linear / constant" begin
        x = Float64[0.0, 1.0, 2.0, 3.0]
        y = Float64[0.0, 1.0, 0.0, 1.0]
        xi = range(-0.5, 3.5, 9)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:linear, pad_data=:constant)
        true_result = [0.0, -1.7763568394002505e-15, 0.5861167655113347,
            0.9999999999999998, 0.5015646065427324,
            -2.42861286636753e-16, 0.41861223832128147,
            0.9999999999999993, 1.0]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "linear / none" begin
        x = Float64[0.0, 1.0, 2.0, 3.0]
        y = Float64[0.0, 1.0, 0.0, 1.0]
        xi = range(-0.5, 3.5, 9)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:linear, pad_data=:none)
        true_result = [-0.5, -1.1102230246251565e-16, 0.9548390432176067,
            0.9999999999999999, 0.5061519335211898,
            -1.1102230246251565e-16, 0.18162885699253484, 1.0, 1.5]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "constant / none" begin
        x = Float64[0.0, 1.0, 2.0, 3.0]
        y = Float64[0.0, 1.0, 0.0, 1.0]
        xi = range(-0.5, 3.5, 9)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:constant, pad_data=:none)
        true_result = [0.0, -1.1102230246251565e-16, 0.9548390432176067,
            0.9999999999999999, 0.5061519335211898,
            -1.1102230246251565e-16, 0.18162885699253484, 1.0, 1.0]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "biharmonic / none" begin
        x = Float64[0.0, 1.0, 2.0, 3.0]
        y = Float64[0.0, 1.0, 0.0, 1.0]
        xi = range(-0.5, 3.5, 9)
        result = interp_biharmonic_spline(x, y, xi; extrapolate_method=:biharmonic, pad_data=:none)
        true_result = [-2.3709643220609977, -1.1102230246251565e-16,
            0.9548390432176067, 0.9999999999999999,
            0.5061519335211898, -1.1102230246251565e-16,
            0.1816288569925348, 1.0, 2.801059658186898]
        @test isapprox(result, true_result, atol=eps_level)
    end
end

@testset "Comodo._greens_sq" verbose = true begin
    eps_level = 1e-5
    d = collect(range(0.0, 12.0, 12)) # Distances 
    g = Comodo._greens_sq.(d .^ 2) # Green's function based on squared distance 

    gTrue = d .^ 2 .* (log.(d) .- 1.0) # Green's function standard 
    gTrue[isnan.(gTrue)] .= 0.0 # Replace NaN by zero

    @test all(isapprox(g, gTrue, atol=eps_level))
end

@testset "interp_biharmonic" verbose = true begin
    eps_level = 1e-4
    @testset "3D points 1D data, vectors" begin
        result = interp_biharmonic([[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]], [-10.0, 10.0], [[0.0, 0.0, x] for x in range(-1.0, 1.0, 5)])
        true_result = [-10.0, -7.449961786934791, 0.0, 7.449961786934791, 10.0]
        @test isapprox(result, true_result, atol=eps_level)
    end

    @testset "3D points 1D data, geometry basics point vectors" begin
        result = interp_biharmonic(Point3{Float64}[[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]], [-10.0, 10.0],
            [Point{3,Float64}(0.0, 0.0, x) for x in range(-1.0, 1.0, 5)])
        true_result = [-10.0, -7.449961786934791, 0.0, 7.449961786934791, 10.0]
        @test isapprox(result, true_result, atol=eps_level)
    end
end

@testset "nbezier" verbose = true begin
    eps_level = 1e-4

    @testset "Errors" begin
        P = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0]]
        @test_throws Exception nbezier(P, 1)
    end

    @testset "Vector Point3" begin
        P = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0]]
        n = 10 # Number of points
        V = nbezier(P, n) # Get Bezier fit points
        expected = Point3{Float64}[[0.0, 0.0, 0.0],
            [0.29766803840877915, 0.034293552812071325, 0.0013717421124828531],
            [0.5294924554183813, 0.1262002743484225, 0.010973936899862825],
            [0.7037037037037037, 0.25925925925925924, 0.037037037037037035],
            [0.8285322359396433, 0.4170096021947874, 0.0877914951989026],
            [0.9122085048010974, 0.5829903978052127, 0.1714677640603567],
            [0.9629629629629629, 0.7407407407407407, 0.2962962962962963],
            [0.9890260631001372, 0.8737997256515775, 0.4705075445816187],
            [0.9986282578875172, 0.9657064471879286, 0.7023319615912208],
            [1.0, 1.0, 1.0]]
        @test typeof(V) == typeof(P)
        @test length(V) == n
        @test isapprox(V, expected, atol=eps_level)
    end

end

@testset "lerp" verbose = true begin

    @testset "Errors" begin
        @test_throws DimensionMismatch lerp([0.0, 1.0], [0.0, 10.0, 5.0], 0.5)
    end

    @testset "1D" begin
        @test lerp([0.0, 1.0], [0.0, 10.0], 0.5) == 5.0 # Single value interpolation site
        @test lerp([0.0, 1.0], [0.0, 10.0], range(0.0, 1.0, 3)) == [0.0, 5.0, 10.0] # Range of sites
        @test lerp([0.0, 1.0], [0.0, 10.0], range(0.0, 1.0, 3)) == [0.0, 5.0, 10.0] # Range of sites    
        @test lerp([0.0, 1.0], [0.0, 10.0], [0.0, 0.5, 1.0]) == [0.0, 5.0, 10.0] # Vector of sites
        @test lerp(range(0.0, 1.0, 3), range(0.0, 10.0, 3), range(0.0, 1.0, 3)) == [0.0, 5.0, 10.0] # ranged sites, data, and values
    end

    @testset "3D points" begin
        eps_level = 1e-4
        np = 10
        t = range(0.0, 2.0*π, np) # Parameterisation metric
        V = [Point{3,Float64}(cos(t[i]), sin(t[i]), t[i]/(2.0*π)) for i in eachindex(t)] # ND data, here 3D points
        np_i = np*3
        ti = range(minimum(t)-0.5, maximum(t) + 0.5, np_i)

        @test isapprox(lerp(t, V, ti), Point3{Float64}[[1.167558325036443, -0.46036271447926463, -0.07957747154594766], [1.0833956815191297, -0.22912775185383769, -0.03960661143933059], [0.9992330380018164, 0.0021072107715893167, 0.0003642486672864905], [0.9150703944845031, 0.23334217339701627, 0.04033510877390357], [0.8309077509671899, 0.46457713602244327, 0.08030596888052065], [0.7171768097594708, 0.6710013509613107, 0.12027682898713773], [0.504069515472875, 0.7940389046839496, 0.1602476890937548], [0.29096222118627935, 0.9170764584065885, 0.2002185492003719], [0.06471611212984507, 0.9656000907937172, 0.24018940930698895], [-0.17762056150557648, 0.9228695968166506, 0.28016026941360606], [-0.419957235140998, 0.8801391028395841, 0.32013112952022316], [-0.6059298257654833, 0.7397831533655452, 0.36010198962684026], [-0.7641038558835915, 0.5512786847171849, 0.40007284973345736], [-0.9222778860016999, 0.3627742160688245, 0.4400437098400744], [-0.9396926207859084, 0.12303755372263896, 0.48001456994669145], [-0.9396926207859084, -0.12303755372263873, 0.5199854300533086], [-0.9222778860017001, -0.36277421606882426, 0.5599562901599257], [-0.7641038558835918, -0.5512786847171848, 0.5999271502665426], [-0.6059298257654835, -0.7397831533655452, 0.6398980103731597], [-0.41995723514099864, -0.880139102839584, 0.6798688704797768], [-0.17762056150557712, -0.9228695968166505, 0.7198397305863939], [0.06471611212984442, -0.9656000907937171, 0.759810590693011], [0.29096222118627946, -0.9170764584065884, 0.7997814507996283], [0.5040695154728753, -0.7940389046839496, 0.8397523109062452], [0.7171768097594708, -0.6710013509613109, 0.8797231710128623], [0.8309077509671898, -0.46457713602244327, 0.9196940311194793], [0.9150703944845031, -0.23334217339701638, 0.9596648912260964], [0.9992330380018164, -0.0021072107715894555, 0.9996357513327135], [1.0833956815191297, 0.22912775185383755, 1.0396066114393308], [1.167558325036443, 0.46036271447926436, 1.0795774715459476]], atol=eps_level)
    end

    @testset "ND" begin
        @test lerp([0.0, 1.0], [[0.0, 10.0, 20.0, 30.0], [10.0, 20.0, 30.0, 40.0]], 0.5) == [5.0, 15.0, 25.0, 35.0] # Single value interpolation site
        @test lerp([0.0, 1.0], [[0.0, 10.0, 20.0, 30.0], [10.0, 20.0, 30.0, 40.0]], [0.0, 0.5, 1.0]) == [[0.0, 10.0, 20.0, 30.0], [5.0, 15.0, 25.0, 35.0], [10.0, 20.0, 30.0, 40.0]] # Single value interpolation site
    end

    @test Comodo.lerp([0.0, 1.0], [0.0, 10.0], 0.5) == 5.0 # Vector input
    @test Comodo.lerp(range(0.0, 1.0, 3), range(0.0, 10.0, 3), 0.5) == 5.0 # range input
end

@testset "dist" verbose = true begin
    eps_level = 1e-4

    @testset "vector to vector" begin
        v1 = Float64[0, 0, 0]
        v2 = Float64[0, 0, 5]
        result = dist(v1, v2)
        @test result == [0.0 0.0 5.0; 0.0 0.0 5.0; 0.0 0.0 5.0]
    end

    @testset "vectors to vector" begin
        v1 = [[1, 2, 3], [0, 0, 0]]
        v2 = [0, 0, 0]
        result = dist(v1, v2)
        @test result isa Matrix
        @test isapprox(result, [3.7416573867739413; 0.0;;], atol=eps_level)
    end

    @testset "vector to vectors" begin
        v1 = [[1, 2, 3], [0, 0, 0]]
        v2 = [0, 0, 0]
        result = dist(v2, v1)
        @test result isa Matrix
        @test isapprox(result, [3.7416573867739413 0.0], atol=eps_level)
    end

    @testset "vector of points to vector of points" begin
        V1 = Vector{Point{3,Float64}}(undef, 4)
        V1[1] = Point{3,Float64}(1.0, 0.0, 0.0)
        V1[2] = Point{3,Float64}(0.0, 1.0, 0.0)
        V1[3] = Point{3,Float64}(0.0, 0.0, 1.0)
        V1[4] = Point{3,Float64}(1.0, 1.0, 1.0)

        V2 = Vector{Point{3,Float64}}(undef, 3)
        V2[1] = Point{3,Float64}(π, 0.0, 0.0)
        V2[2] = Point{3,Float64}(0.0, π, 0.0)
        V2[3] = Point{3,Float64}(0.0, 0.0, π)

        result = dist(V1, V2)
        eps_level = maximum(eps.(result))

        @test size(result, 1) == length(V1)
        @test size(result, 2) == length(V2)
        @test isapprox(result, [2.141592653589793 3.296908309475615 3.296908309475615;
            3.296908309475615 2.141592653589793 3.296908309475615;
            3.296908309475615 3.296908309475615 2.141592653589793;
            2.5664019743426345 2.5664019743426345 2.5664019743426345], atol=eps_level)
    end
end

@testset "mindist" begin
    eps_level = 1e-4

    # Basic use
    V1 = Point3{Float64}[[1.0, 2.0, 3.0], [0.0, 0.0, 0.0], [pi, -10.0, 2.5]]
    V2 = Point3{Float64}[[4.0, 5.0, 6.0], [0.0, 0.0, 0.0]]
    D = mindist(V1, V2)
    @test D isa Vector{Float64}
    @test isapprox(D, [3.7416573867739413, 0.0, 10.775880678677236], atol=eps_level)

    # Also outputting index
    D, ind = mindist(V1, V2; getIndex=Val(true))
    @test D isa Vector{Float64}
    @test isapprox(D, [3.7416573867739413, 0.0, 10.775880678677236], atol=eps_level)
    @test ind == [2, 2, 2]

    # Snap to self for self distances
    D, ind = mindist(V1, V1; getIndex=Val(true), skipSelf=false)
    @test D isa Vector{Float64}
    @test isapprox(D, [0.0, 0.0, 0.0], atol=eps_level)
    @test ind == [1, 2, 3]

    # Do not snap to self if self is avoided
    D, ind = mindist(V1, V1; getIndex=Val(true), skipSelf=true)
    @test D isa Vector{Float64}
    @test isapprox(D, [3.7416573867739413, 3.7416573867739413, 10.775880678677236], atol=eps_level)
    @test ind == [2, 1, 2]
end

@testset "unique_dict_index" begin
    arr = [1, 2, 3, 3, 3, 4, 4, 4, 5]
    result1, result2 = gunique(arr; return_index=Val(true))
    @test result1 == [1, 2, 3, 4, 5]
    @test result2 == [1, 2, 3, 6, 9]

    arr = [[1, 2, 3], [3, 2, 1], [4, 5, 6]]
    result1, result2 = gunique(arr; return_index=Val(true), sort_entries=true)
    @test result1 == [[1, 2, 3], [4, 5, 6]]
    @test result2 == [1, 3]
end

@testset "unique_dict_index_inverse" begin
    arr = [1, 2, 3, 3, 3, 4, 4, 4, 5]
    result1, result2, result3 = gunique(arr; return_index=Val(true), return_inverse=Val(true))
    @test result1 == [1, 2, 3, 4, 5]
    @test result2 == [1, 2, 3, 6, 9]
    @test result3 == [1, 2, 3, 3, 3, 4, 4, 4, 5]

    arr = [[1, 2, 3], [3, 2, 1], [4, 5, 6]]
    result1, result2, result3 = gunique(arr; return_index=Val(true), return_inverse=Val(true), sort_entries=true)
    @test result1 == [[1, 2, 3], [4, 5, 6]]
    @test result2 == [1, 3]
    @test result3 == [1, 1, 2]
end

@testset "unique_dict_index_count" begin
    arr = [1, 2, 3, 3, 3, 4, 4, 4, 5]
    result1, result2, result3 = gunique(arr; return_index=Val(true), return_counts=Val(true))
    @test result1 == [1, 2, 3, 4, 5]
    @test result2 == [1, 2, 3, 6, 9]
    @test result3 == [1, 1, 3, 3, 1]

    arr = [[1, 2, 3], [3, 2, 1], [4, 5, 6]]
    result1, result2, result3 = gunique(arr; return_index=Val(true), return_counts=Val(true), sort_entries=true)
    @test result1 == [[1, 2, 3], [4, 5, 6]]
    @test result2 == [1, 3]
    @test result3 == [2, 1]
end

@testset "unique_dict_index_inverse_count" begin
    arr = [1, 2, 3, 3, 3, 4, 4, 4, 5]
    result1, result2, result3, result4 = gunique(arr, return_index=Val(true), return_inverse=Val(true), return_counts=Val(true))
    @test result1 == [1, 2, 3, 4, 5]
    @test result2 == [1, 2, 3, 6, 9]
    @test result3 == [1, 2, 3, 3, 3, 4, 4, 4, 5]
    @test result4 == [1, 1, 3, 3, 1]

    arr = [[1, 2, 3], [3, 2, 1], [4, 5, 6]]
    result1, result2, result3, result4 = gunique(arr, return_index=Val(true), return_inverse=Val(true), return_counts=Val(true), sort_entries=true)
    @test result1 == [[1, 2, 3], [4, 5, 6]]
    @test result2 == [1, 3]
    @test result3 == [1, 1, 2]
    @test result4 == [2, 1]
end

@testset "unique_dict_count" begin
    arr = [1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 5]
    result1, result2 = gunique(arr; return_counts=Val(true))
    @test result1 == [1, 2, 3, 4, 5]
    @test result2 == [3, 4, 2, 1, 1]

    arr = [[1, 2, 3], [3, 2, 1], [4, 5, 6]]
    result1, result2 = gunique(arr; return_counts=Val(true), sort_entries=true)
    @test result1 == [[1, 2, 3], [4, 5, 6]]
    @test result2 == [2, 1]
end

@testset "unique_dict_inverse" begin
    arr = [1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 5]
    result1, result2 = gunique(arr; return_inverse=Val(true))
    @test result1 == [1, 2, 3, 4, 5]
    @test result2 == [1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 5]

    arr = [[1, 2, 3], [3, 2, 1], [4, 5, 6]]
    result1, result2 = gunique(arr; return_inverse=Val(true), sort_entries=true)
    @test result1 == [[1, 2, 3], [4, 5, 6]]
    @test result2 == [1, 1, 2]
end

@testset "unique_dict" begin
    arr = [1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 5]
    result1, result2, result3 = gunique(arr; return_index=Val(true), return_inverse=Val(true))
    @test result1 == [1, 2, 3, 4, 5]
    @test result2 == [1, 4, 8, 10, 11]
    @test result3 == [1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 5]
end

@testset "occursonce" verbose = true begin
    @testset "vector input" begin
        # Vector of integers
        A = [3, 2, 3, 4, 2, 5, 6]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A) == B_true
        @test occursonce(A) isa BitVector
        @inferred occursonce(A)

        # Vector of floats
        A = [3.1, 2.0, 3.1, 4.5, 2.0, 5.0, 6.0]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A) == B_true

        # Vector of strings
        A = ["three", "two", "three", "four", "two", "five", "six"]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A) == B_true
    end

    @testset "vector vectors" begin
        # Vector of integers (pre-sorted)
        A = [[3, 1], [2, 0], [3, 1], [4, 0], [2, 0], [5, 0], [6, 0]]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A) == B_true

        # Vector of vectors (not sorted)
        A = [[3, 1], [2, 0], [1, 3], [4, 0], [2, 0], [5, 0], [6, 0]]
        B_true = Bool[1, 0, 1, 1, 0, 1, 1]
        @test occursonce(A) == B_true

        # Vector of vectors pre-sorting used
        A = [[3, 1], [2, 0], [1, 3], [4, 0], [2, 0], [5, 0], [6, 0]]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A; sort_entries=true) == B_true
    end

    @testset "vector edges or faces" begin
        # Vector of integers (pre-sorted)
        A = LineFace{Int}[[3, 1], [2, 0], [3, 1], [4, 0], [2, 0], [5, 0], [6, 0]]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A) == B_true

        # Vector of vectors (not sorted)
        A = LineFace{Int}[[3, 1], [2, 0], [1, 3], [4, 0], [2, 0], [5, 0], [6, 0]]
        B_true = Bool[1, 0, 1, 1, 0, 1, 1]
        @test occursonce(A) == B_true

        # Vector of vectors pre-sorting used
        A = LineFace{Int}[[3, 1], [2, 0], [1, 3], [4, 0], [2, 0], [5, 0], [6, 0]]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A; sort_entries=true) == B_true

        # Vector of integers (pre-sorted)
        A = TriangleFace{Int}[[3, 1, 2], [2, 1, 2], [3, 1, 2], [4, 1, 2], [2, 1, 2], [5, 1, 2], [6, 1, 2]]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A) == B_true

        # Vector of vectors (not sorted)
        A = TriangleFace{Int}[[3, 1, 2], [2, 1, 2], [3, 2, 1], [4, 1, 2], [2, 1, 2], [5, 1, 2], [6, 1, 2]]
        B_true = Bool[1, 0, 1, 1, 0, 1, 1]
        @test occursonce(A) == B_true

        # Vector of vectors pre-sorting used
        A = TriangleFace{Int}[[3, 1, 2], [2, 1, 2], [3, 2, 1], [4, 1, 2], [2, 1, 2], [5, 1, 2], [6, 1, 2]]
        B_true = Bool[0, 0, 0, 1, 0, 1, 1]
        @test occursonce(A; sort_entries=true) == B_true
    end
end

@testset "gunique" begin
    r1, r2, r3, r4 = gunique([1, 2, 3, 3, 3, 4, 4, 4, 5]; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), return_counts=Val(true), sort_entries=false)
    @test r1 == [1, 2, 3, 4, 5]
    @test r2 == [1, 2, 3, 6, 9]
    @test r3 == [1, 2, 3, 3, 3, 4, 4, 4, 5]
    @test r4 == [1, 1, 3, 3, 1]

    r1, r2, r3 = gunique([1, 2, 3, 3, 3, 4, 4, 4, 5]; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), return_counts=Val(false), sort_entries=false)
    @test r1 == [1, 2, 3, 4, 5]
    @test r2 == [1, 2, 3, 6, 9]
    @test r3 == [1, 2, 3, 3, 3, 4, 4, 4, 5]

    r1, r2 = gunique([1, 2, 3, 3, 3, 4, 4, 4, 5]; return_unique=Val(true), return_index=Val(false), return_inverse=Val(false), return_counts=Val(true), sort_entries=false)
    @test r1 == [1, 2, 3, 4, 5]
    @test r2 == [1, 1, 3, 3, 1]

    r1, r2 = gunique([1, 2, 3, 3, 3, 4, 4, 4, 5]; return_unique=Val(true), return_index=Val(false), return_inverse=Val(true), return_counts=Val(false), sort_entries=false)
    @test r1 == [1, 2, 3, 4, 5]
    @test r2 == [1, 2, 3, 3, 3, 4, 4, 4, 5]

    r1, r2 = gunique([1, 2, 3, 3, 3, 4, 4, 4, 5]; return_unique=Val(true), return_index=Val(true), return_inverse=Val(false), return_counts=Val(false), sort_entries=false)
    @test r1 == [1, 2, 3, 4, 5]
    @test r2 == [1, 2, 3, 6, 9]

    r1 = gunique([1, 2, 3, 3, 3, 4, 4, 4, 5]; return_unique=Val(true), return_index=Val(false), return_inverse=Val(false), return_counts=Val(false), sort_entries=false)
    @test r1 == [1, 2, 3, 4, 5]
end

@testset "unique_simplices" verbose = true begin
    @testset "Single triangle" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]
        F_uni, ind1, ind2 = unique_simplices(F)
        @test F_uni == F
        F_uni, ind1, ind2 = unique_simplices(F, V)
        @test F_uni == F
    end

    @testset "Set of two triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 2, 3)]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]
        F_uni, ind1, ind2 = unique_simplices(F)
        @test F_uni == [F[1]]
        @test F_uni == F[ind1]
        @test F_uni[ind2] == F
        F_uni, ind1, ind2 = unique_simplices(F, V)
        @test F_uni == [F[1]]
        @test F_uni == F[ind1]
        @test F_uni[ind2] == F
    end
end

@testset "ind2sub" verbose = true begin

    @testset "Errors" begin
        A = rand(6, 8)

        # Test for out of range indices
        @test_throws BoundsError ind2sub(size(A), -1)
        @test_throws BoundsError ind2sub(size(A), length(A)+1)
    end

    ind = [1, 2, 3, 4, 8, 12, 30]

    @testset "1D i.e. Vector" begin
        A = rand(30)
        IJK_A = ind2sub(size(A), ind)
        @test all([A[ind[i]] == A[IJK_A[i][1]] for i in eachindex(ind)])
        @test isempty(ind2sub(size(A), Int[])) # Check if empty is returned
    end

    @testset "2D i.e. 2D Matrix" begin
        B = rand(5, 6)
        IJK_B = ind2sub(size(B), ind)
        @test all([B[ind[i]] == B[IJK_B[i][1], IJK_B[i][2]] for i in eachindex(ind)])
    end

    @testset "3D i.e. 3D matrix" begin
        C = rand(3, 5, 2)
        IJK_C = ind2sub(size(C), ind)
        @test all([C[ind[i]] == C[IJK_C[i][1], IJK_C[i][2], IJK_C[i][3]] for i in eachindex(ind)])
    end

    @testset "Vector specifying size" begin
        C = rand(3, 5, 2)
        IJK_C = ind2sub(collect(size(C)), ind)
        @test all([C[ind[i]] == C[IJK_C[i][1], IJK_C[i][2], IJK_C[i][3]] for i in eachindex(ind)])
    end

    @testset "Tuple specifying indices" begin
        C = rand(3, 5, 2)
        ind_tuple = Tuple(ind[i] for i in eachindex(ind))
        IJK_C = ind2sub(collect(size(C)), ind_tuple)
        @test all([C[ind_tuple[i]] == C[IJK_C[i][1], IJK_C[i][2], IJK_C[i][3]] for i in eachindex(ind_tuple)])
    end
end

@testset "sub2ind" verbose = true begin
    ind = [1, 2, 3, 4, 8, 12, 30]
    A = rand(30)
    IJK_A = [[1], [2], [3], [4], [8], [12], [30]]
    B = rand(5, 6)
    IJK_B = [[1, 1], [2, 1], [3, 1], [4, 1], [3, 2], [2, 3], [5, 6]]
    C = rand(3, 5, 2)
    IJK_C = [[1, 1, 1], [2, 1, 1], [3, 1, 1], [1, 2, 1], [2, 3, 1], [3, 4, 1], [3, 5, 2]]

    @testset "Errors" begin
        @test_throws BoundsError sub2ind(size(A), [-1])
        @test_throws BoundsError sub2ind(size(A), [length(A)+1])

        @test_throws BoundsError sub2ind(size(B), [-1, 1])
        @test_throws BoundsError sub2ind(size(B), [1, length(B)+1])

        @test_throws BoundsError sub2ind(size(C), [-1, 1, 1])
        @test_throws BoundsError sub2ind(size(C), [length(C)+1, 1, 1])
    end

    @testset "1D i.e. Vector" begin
        @test [A[i] for i in sub2ind(size(A), IJK_A)]==A[ind]
    end

    @testset "2D i.e. 2D Matrix" begin
        @test [B[i] for i in sub2ind(size(B), IJK_B)]==B[ind]
    end

    @testset "3D i.e. 3D matrix" begin
        @test [C[i] for i in sub2ind(size(C), IJK_C)]==C[ind]
    end

    @testset "Vector specifying indices 1D" begin
        @test [sub2ind(size(A), [i])[1] for i in ind]==ind # IJK = ind for 1D case
    end

    @testset "Vector specifying size" begin
        @test sub2ind(collect(size(C)), IJK_C)==ind
    end

    @testset "length(siz) == length(A)" begin
        @test sub2ind([2, 4, 6, 10, 5, 12], [1, 2, 3, 3, 2, 5]) == 10195
    end
end

@testset "meshedges" verbose = true begin
    @testset "Single triangle" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        E = meshedges(F)
        @test E == LineFace{Int}[[1, 2], [2, 3], [3, 1]]
    end

    @testset "Single quad" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        E = meshedges(F)
        @test E == LineFace{Int}[[1, 2], [2, 3], [3, 4], [4, 1]]
    end

    @testset "Single quad edge_types" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        E = meshedges(F; unique_only=true, edgetypes=[1, 3])
        @test E == LineFace{Int}[[1, 2], [3, 4]]
    end

    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 4, 3)]
        E = meshedges(F)
        @test E == LineFace{Int}[[1, 2], [1, 4], [2, 3], [4, 3], [3, 1], [3, 1]]
    end

    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(6, 5, 4, 3)]
        E = meshedges(F)
        @test E == LineFace{Int}[[1, 2], [6, 5], [2, 3], [5, 4], [3, 4], [4, 3], [4, 1], [3, 6]]
    end

    @testset "Mixed mesh" begin
        F1, V1 = cube(1.0)
        F2, V2 = tetrahedron(1.0)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        E = meshedges(F)
        @test E == LineFace{Int64}[LineFace{Int64}(1, 2), LineFace{Int64}(2, 3), LineFace{Int64}(3, 4), LineFace{Int64}(4, 1), LineFace{Int64}(8, 7), LineFace{Int64}(7, 6), LineFace{Int64}(6, 5), LineFace{Int64}(5, 8), LineFace{Int64}(8, 5), LineFace{Int64}(5, 1), LineFace{Int64}(1, 4), LineFace{Int64}(4, 8), LineFace{Int64}(6, 7), LineFace{Int64}(7, 3), LineFace{Int64}(3, 2), LineFace{Int64}(2, 6), LineFace{Int64}(7, 8), LineFace{Int64}(8, 4), LineFace{Int64}(4, 3), LineFace{Int64}(3, 7), LineFace{Int64}(5, 6), LineFace{Int64}(6, 2), LineFace{Int64}(2, 1), LineFace{Int64}(1, 5), LineFace{Int64}(9, 10), LineFace{Int64}(10, 11), LineFace{Int64}(11, 9), LineFace{Int64}(12, 10), LineFace{Int64}(10, 9), LineFace{Int64}(9, 12), LineFace{Int64}(12, 11), LineFace{Int64}(11, 10), LineFace{Int64}(10, 12), LineFace{Int64}(12, 9), LineFace{Int64}(9, 11), LineFace{Int64}(11, 12)]
    end

    @testset "Mesh" begin
        F, V = cube(1.0)
        M = GeometryBasics.Mesh(V, F)
        E = meshedges(M, unique_only=true)
        @test E == [LineFace{Int64}(1, 2), LineFace{Int64}(8, 7),
            LineFace{Int64}(8, 5), LineFace{Int64}(6, 7),
            LineFace{Int64}(5, 6), LineFace{Int64}(2, 3),
            LineFace{Int64}(5, 1), LineFace{Int64}(7, 3),
            LineFace{Int64}(8, 4), LineFace{Int64}(6, 2),
            LineFace{Int64}(3, 4), LineFace{Int64}(1, 4)]
    end
end

@testset "icosahedron" begin
    eps_level = 1e-6
    r = 1.0
    ϕ = Float64(Base.MathConstants.golden) # (1.0+sqrt(5.0))/2.0, Golden ratio
    s = r/sqrt(ϕ + 2.0)
    t = ϕ*s
    F, V = icosahedron(r)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == 20
    @test isapprox(V[1], [0.0, -s, -t], atol=eps_level)

    F, V = icosahedron(Float32, r)
    @test isa(V, Vector{Point{3,Float32}})
end

@testset "octahedron" begin
    eps_level = 1e-6
    r = 1.0
    s = r/sqrt(2.0)
    F, V = octahedron(1.0)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == 8
    @test isapprox(V[1], [-s, -s, 0.0], atol=eps_level)

    F, V = octahedron(Float32, r)
    @test isa(V, Vector{Point{3,Float32}})
end

@testset "dodecahedron" begin
    eps_level = 1e-6
    r = 2.5 # Radius
    h = 1.0/Base.MathConstants.golden
    s = r/sqrt(3.0) # Scaling factor
    t = s * (1.0 + h)
    w = s * (1.0 - h^2)

    F, V = dodecahedron(r)
    @test isa(F, Vector{NgonFace{5,Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == 12
    @test isapprox(V[1], [-s, -s, -s], atol=eps_level)

    F, V = dodecahedron(Float32, r)
    @test isa(V, Vector{Point{3,Float32}})
end

@testset "cube" begin
    eps_level = 1e-6
    r = 1.0
    s = r/sqrt(3.0)
    F, V = cube(1.0)
    @test isa(F, Vector{QuadFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == 6
    @test isapprox(V[1], [-s, -s, -s], atol=eps_level)

    F, V = cube(Float32, r)
    @test isa(V, Vector{Point{3,Float32}})
end

@testset "tetrahedron" begin
    eps_level = 1e-6
    r = 1.0
    a = r*sqrt(2.0)/sqrt(3.0)
    b = -r*sqrt(2.0)/3.0
    c = -r/3.0
    F, V = tetrahedron(1.0)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == 4
    @test isapprox(V[1], [-a, b, c], atol=eps_level)

    F, V = tetrahedron(Float32, r)
    @test isa(V, Vector{Point{3,Float32}})
end

@testset "platonicsolid" begin
    eps_level = 1e-6

    r = 2.5 # Radius
    lv = [4, 8, 6, 12, 20] # Correct vertex numbers
    lf = [4, 6, 8, 20, 12] # Correct vertex numbers

    for q=1:5
        F, V = platonicsolid(q, r) # icosahedron
        @test isa(F, Vector{NgonFace{m,TF}} where m where TF<:Integer)
        @test length(F) == lf[q]
        @test length(V) == lv[q]
        @test isapprox(mean(norm.(V)), r, atol=eps_level)

        F, V = platonicsolid(Float32, q, r)
        @test isa(V, Vector{Point{3,Float32}})
    end
end

@testset "tofaces" verbose = true begin
    # Edges matrix and vector
    Fem = [1 2; 4 5]
    Fev = [[1, 2], [4, 5]]

    # Triangles matrix and vector
    Ftm = [1 2 3; 4 5 6]
    Ftv = [[1, 2, 3], [4, 5, 6]]

    # Quads matrix and vector
    Fqm = [1 2 3 4; 5 6 7 8]
    Fqv = [[1, 2, 3, 4], [5, 6, 7, 8]]

    # Ngons (pentagons) matrix and vector
    Fnm = [1 2 3 4 5; 6 7 8 9 10]
    Fnv = [[1, 2, 3, 4, 5], [6, 7, 8, 9, 10]]

    # Imported triangular mesh 
    fileName_mesh = joinpath(comododir(), "assets", "stl", "stanford_bunny_low.stl")
    M = load(fileName_mesh)

    @testset "Matrix input" verbose = true begin
        Fem_G = tofaces([Fem[1, :]])
        @testset "1 LineFace" begin
            @test isa(Fem_G, Vector{GeometryBasics.LineFace{Int}})
            @test length(Fem_G) == 1
        end

        Ftm_G = tofaces([Ftm[1, :]])
        @testset "1 TriangleFace" begin
            @test isa(Ftm_G, Vector{GeometryBasics.TriangleFace{Int}})
            @test length(Ftm_G) == 1
        end

        Fqm_G = tofaces([Fqm[1, :]])
        @testset "1 QuadFace" begin
            @test isa(Fqm_G, Vector{GeometryBasics.QuadFace{Int}})
            @test length(Fqm_G) == 1
        end

        Fnm_G = tofaces([Fnm[1, :]])
        @testset "1 NgonFace" begin
            @test isa(Fnm_G, Vector{GeometryBasics.NgonFace{5,Int}})
            @test length(Fnm_G) == 1
        end

        Fem_G = tofaces(Fem)
        @testset "LineFace" begin
            @test isa(Fem_G, Vector{GeometryBasics.LineFace{Int}})
            @test length(Fem_G) == size(Fem, 1)
        end

        Ftm_G = tofaces(Ftm)
        @testset "TriangleFace" begin
            @test isa(Ftm_G, Vector{GeometryBasics.TriangleFace{Int}})
            @test length(Ftm_G) == size(Ftm, 1)
        end

        Fqm_G = tofaces(Fqm)
        @testset "QuadFace" begin
            @test isa(Fqm_G, Vector{GeometryBasics.QuadFace{Int}})
            @test length(Fqm_G) == size(Fqm, 1)
        end

        Fnm_G = tofaces(Fnm)
        @testset "NgonFace" begin
            @test isa(Fnm_G, Vector{GeometryBasics.NgonFace{5,Int}})
            @test length(Fnm_G) == size(Fnm, 1)
        end
    end

    @testset "vector input" verbose = true begin
        Fev_G = tofaces([Fev[1]])
        @testset "1 LineFace" begin
            @test isa(Fev_G, Vector{GeometryBasics.LineFace{Int}})
            @test length(Fev_G) == 1
        end

        Ftv_G = tofaces([Ftv[1]])
        @testset "1 TriangleFace" begin
            @test isa(Ftv_G, Vector{GeometryBasics.TriangleFace{Int}})
            @test length(Ftv_G) == 1
        end

        Fqv_G = tofaces([Fqv[1]])
        @testset "1 QuadFace" begin
            @test isa(Fqv_G, Vector{GeometryBasics.QuadFace{Int}})
            @test length(Fqv_G) == 1
        end

        Fnv_G = tofaces([Fnv[1]])
        @testset "1 NgonFace" begin
            @test isa(Fnv_G, Vector{GeometryBasics.NgonFace{5,Int}})
            @test length(Fnv_G) == 1
        end

        Fev_G = tofaces(Fev)
        @testset "LineFace" begin
            @test isa(Fev_G, Vector{GeometryBasics.LineFace{Int}})
            @test length(Fev_G) == length(Fev)
        end

        Ftv_G = tofaces(Ftv)
        @testset "TriangleFace" begin
            @test isa(Ftv_G, Vector{GeometryBasics.TriangleFace{Int}})
            @test length(Ftv_G) == length(Ftv)
        end

        Fqv_G = tofaces(Fqv)
        @testset "QuadFace" begin
            @test isa(Fqv_G, Vector{GeometryBasics.QuadFace{Int}})
            @test length(Fqv_G) == length(Fqv)
        end

        Fnv_G = tofaces(Fnv)
        @testset "NgonFace" begin
            @test isa(Fnv_G, Vector{GeometryBasics.NgonFace{5,Int}})
            @test length(Fnv_G) == length(Fnv)
        end

        Fnv_G2 = tofaces(Fnv_G)
        @testset "NgonFace no change" begin
            @test isa(Fnv_G2, Vector{GeometryBasics.NgonFace{5,Int}})
            @test length(Fnv_G2) == length(Fnv_G)
        end

        @testset "Imported mesh points offset integer based" verbose = true begin
            Fme = [NgonFace{2,OffsetInteger{-1,UInt32}}(1, 2),
                NgonFace{2,OffsetInteger{-1,UInt32}}(2, 3)]

            Fmt = [NgonFace{3,OffsetInteger{-1,UInt32}}(1, 2, 3),
                NgonFace{3,OffsetInteger{-1,UInt32}}(2, 3, 4)]

            Fmq = [NgonFace{4,OffsetInteger{-1,UInt32}}(1, 2, 3, 4),
                NgonFace{4,OffsetInteger{-1,UInt32}}(3, 4, 5, 6)]

            Fmn = [NgonFace{5,OffsetInteger{-1,UInt32}}(1, 2, 3, 4, 5),
                NgonFace{5,OffsetInteger{-1,UInt32}}(3, 4, 5, 6, 7)]

            @testset "edges" begin
                F = tofaces(Fme)
                @test isa(F, Vector{GeometryBasics.LineFace{Int}})
                @test length(F) == length(Fme)
                @test Fme[1] == F[1]
            end

            @testset "Triangles" begin
                F = tofaces(Fmt)
                @test isa(F, Vector{GeometryBasics.TriangleFace{Int}})
                @test length(F) == length(Fmt)
                @test Fmt[1] == F[1]
            end

            @testset "Quads" begin
                F = tofaces(Fmq)
                @test isa(F, Vector{GeometryBasics.QuadFace{Int}})
                @test length(F) == length(Fmq)
                @test Fmq[1] == F[1]
            end

            @testset "NgonFace" begin
                F = tofaces(Fmn)
                @test isa(F, Vector{GeometryBasics.NgonFace{5,Int}})
                @test length(F) == length(Fmn)
                @test Fmn[1] == F[1]
            end
        end
    end
end

@testset "topoints" verbose = true begin
    @testset "Matrix input" begin
        V = topoints(rand(10, 3))
        @test isa(V, Vector{Point3{Float64}})
        @test length(V) == 10
    end

    @testset "Vector Float64" begin
        Vv = [rand(3) for _ in 1:5]
        V = topoints(Vv)
        @test isa(V, Vector{Point3{Float64}})
        @test length(V) == 5
    end

    @testset "Vector Vec3" begin
        Vv = rand(Vec{3,Float64}, 5)
        V = topoints(Vv)
        @test isa(V, Vector{Point3{Float64}})
        @test length(V) == 5
    end

    @testset "Vector Vec{m,Float64}}" begin
        m = 4
        Vv = rand(Vec{m,Float64}, 5)
        V = topoints(Vv)
        @test isa(V, Vector{Point{m,Float64}})
        @test length(V) == 5

        m = 5
        Vv = rand(Vec{m,Float64}, 5)
        V = topoints(Vv)
        @test isa(V, Vector{Point{m,Float64}})
        @test length(V) == 5
    end

    @testset "points no change" begin
        # Imported triangular mesh 
        Vv = rand(Point{3,Float64}, 5)
        V = topoints(Vv)
        @test isa(V, Vector{Point3{Float64}})
        @test length(V) == length(Vv)
    end
end

@testset "togeometrybasics_mesh" verbose = true begin

    @testset "Matrix input" begin
        @testset "triangles" begin
            n = 10
            m = 3
            k = 5
            M = togeometrybasics_mesh(rand(n, 3), rand(1:n, k, m))
            @test isa(M, GeometryBasics.Mesh)
            @test length(coordinates(M))==n
            @test length(faces(M))==k
            @test length(faces(M)[1])==m
        end
        @testset "quads" begin
            n = 12
            m = 4
            k = 6
            M = togeometrybasics_mesh(rand(n, 3), rand(1:n, k, m))
            @test isa(M, GeometryBasics.Mesh)
            @test length(coordinates(M))==n
            @test length(faces(M))==k
            @test length(faces(M)[1])==m
        end
    end

    @testset "Vector input" begin
        @testset "triangles" begin
            n = 10
            m = 3
            k = 5
            V = rand(Vec{3,Float64}, n)
            F = [rand(1:n, m) for i=1:k]
            M = togeometrybasics_mesh(V, F)
            @test isa(M, GeometryBasics.Mesh)
            @test length(coordinates(M))==n
            @test length(faces(M))==k
            @test length(faces(M)[1])==m
        end
        @testset "quads" begin
            n = 12
            m = 4
            k = 6
            V = rand(Vec{3,Float64}, n)
            F = [rand(1:n, m) for i=1:k]
            M = togeometrybasics_mesh(V, F)
            @test isa(M, GeometryBasics.Mesh)
            @test length(coordinates(M))==n
            @test length(faces(M))==k
            @test length(faces(M)[1])==m
        end
    end
end

@testset "edgecrossproduct" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}(1, 2, 3)
        V = Vector{Point{3,Float64}}(undef, 3)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        C = edgecrossproduct(F, V)
        @test C == Vec3{Float64}(0.0, 0.0, 0.5)
    end
    @testset "Single quad" begin
        F = QuadFace{Int}(1, 2, 3, 4)
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        C = edgecrossproduct(F, V)
        @test C == Vec3{Float64}(0.0, 0.0, 1.0)
    end
    @testset "Single vector" begin
        F = [1, 2, 3, 4]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        C = edgecrossproduct(F, V)
        @test C == Vec3{Float64}(0.0, 0.0, 1.0)
    end
    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 4, 3)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        C = edgecrossproduct(F, V)
        @test C == [Vec3{Float64}(0.0, 0.0, 0.5), Vec3{Float64}(0.0, 0.0, -0.5)]
    end
    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(6, 5, 4, 3)]
        V = Vector{Point{3,Float64}}(undef, 6)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        V[5] = Point{3,Float64}(2.0, 0.0, 0.0)
        V[6] = Point{3,Float64}(2.0, 1.0, 0.0)
        C = edgecrossproduct(F, V)
        @test C == [Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, -1.0)]
    end
    @testset "Mixed mesh" begin
        # Float64 mixed mesh
        F1, V1 = cube(sqrt(3)/2)
        F2, V2 = tetrahedron(sqrt(3)/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        C = edgecrossproduct(F, V)
        @test C == Vec{3, Float64}[[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -0.816496580927726, 0.288675134594813], [0.0, 0.0, -0.8660254037844389], [0.7071067811865476, 0.4082482904638631, 0.288675134594813], [-0.7071067811865476, 0.4082482904638631, 0.288675134594813]]

        # Float32 mixed mesh
        F1, V1 = cube(Float32, sqrt(Float32(3))/2)
        F2, V2 = tetrahedron(Float32, sqrt(Float32(3))/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        C = edgecrossproduct(F, V)
        @test C == Vec{3, Float32}[[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -0.81649655, 0.28867513], [0.0, 0.0, -0.8660254], [0.7071067, 0.40824828, 0.28867513], [-0.7071067, 0.40824828, 0.28867513]]
    end
end

@testset "facenormal" verbose = true begin
    @testset "Single triangle" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        V = Vector{Point{3,Float64}}(undef, 3)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        N = facenormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0)]
    end
    @testset "Single quad" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        N = facenormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0)]
    end
    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 4, 3)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        N = facenormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, -1.0)]
    end
    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(6, 5, 4, 3)]
        V = Vector{Point{3,Float64}}(undef, 6)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        V[5] = Point{3,Float64}(2.0, 0.0, 0.0)
        V[6] = Point{3,Float64}(2.0, 1.0, 0.0)
        N = facenormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, -1.0)]
    end

    @testset "Mixed mesh" begin
        # Float64 mixed mesh
        F1, V1 = cube(sqrt(3)/2)
        F2, V2 = tetrahedron(sqrt(3)/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        N = facenormal(F, V)
        @test N == Vec{3, Float64}[[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -0.9428090415820635, 0.3333333333333335], [0.0, 0.0, -1.0], [0.8164965809277259, 0.4714045207910317, 0.33333333333333337], [-0.8164965809277259, 0.4714045207910317, 0.33333333333333337]]

        # Float32 mixed mesh
        F1, V1 = cube(Float32, sqrt(Float32(3))/2)
        F2, V2 = tetrahedron(Float32, sqrt(Float32(3))/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        N = facenormal(F, V)
        @test N == Vec{3, Float32}[[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -0.94280905, 0.33333334], [0.0, 0.0, -1.0], [0.81649655, 0.47140455, 0.33333334], [-0.81649655, 0.47140455, 0.33333334]]
    end

    @testset "Mesh" begin
        F, V = cube(1)
        N = facenormal(GeometryBasics.Mesh(V, F))
        @test N == Vec{3,Float64}[[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]]
    end
end

@testset "facearea" verbose = true begin
    @testset "Single triangle" begin
        f = TriangleFace{Int}(1, 2, 3)
        V = Vector{Point{3,Float64}}(undef, 3)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        A = facearea(f, V)
        @test A == 0.5
    end
    @testset "Vector containing single triangle" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        V = Vector{Point{3,Float64}}(undef, 3)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        A = facearea(F, V)
        @test A == [0.5]
    end
    @testset "Single quad" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        A = facearea(F, V)
        @test A == [1.0]
    end
    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 4, 3)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        A = facearea(F, V)
        @test A == [0.5, 0.5]
    end
    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(6, 5, 4, 3)]
        V = Vector{Point{3,Float64}}(undef, 6)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        V[5] = Point{3,Float64}(2.0, 0.0, 0.0)
        V[6] = Point{3,Float64}(2.0, 1.0, 0.0)
        A = facearea(F, V)
        @test A == [1.0, 1.0]
    end
    @testset "Mixed mesh" begin
        # Float64 mixed mesh
        F1, V1 = cube(sqrt(3)/2)
        F2, V2 = tetrahedron(sqrt(3)/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        A = facearea(F, V)
        @test A == [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.8660254037844386, 0.8660254037844389, 0.8660254037844388, 0.8660254037844388]

        # Float32 mixed mesh
        F1, V1 = cube(Float32, sqrt(Float32(3))/2)
        F2, V2 = tetrahedron(Float32, sqrt(Float32(3))/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        A = facearea(F, V)
        @test A == Float32[1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.8660254, 0.8660254, 0.8660253, 0.8660253]
    end
    @testset "Mesh" begin
        F, V = cube(1)
        @test facearea(GeometryBasics.Mesh(V, F)) == [1.3333333333333337, 1.3333333333333337, 1.3333333333333337, 1.3333333333333337, 1.3333333333333337, 1.3333333333333337]
    end
end

@testset "vertexnormal" verbose = true begin
    @testset "Single triangle" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        V = Vector{Point{3,Float64}}(undef, 3)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        N = vertexnormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0)]
    end
    @testset "Single quad" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        N = vertexnormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0)]
    end
    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 4, 3)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(0.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(1.0, 1.0, 0.0)
        N = vertexnormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0)]
    end
    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(3, 4, 5, 6)]
        V = Vector{Point{3,Float64}}(undef, 6)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)
        V[5] = Point{3,Float64}(2.0, 0.0, 0.0)
        V[6] = Point{3,Float64}(2.0, 1.0, 0.0)
        N = vertexnormal(F, V)
        @test N == [Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0), Vec3{Float64}(0.0, 0.0, 1.0)]
    end
    @testset "Mixed mesh" begin
        # Float64 mixed mesh
        F1, V1 = cube(sqrt(3)/2)
        F2, V2 = tetrahedron(sqrt(3)/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        N = vertexnormal(F, V)
        @test N == Vec{3, Float64}[[-0.5773502691896257, -0.5773502691896257, -0.5773502691896257], [-0.5773502691896257, 0.5773502691896257, -0.5773502691896257], [0.5773502691896257, 0.5773502691896257, -0.5773502691896257], [0.5773502691896257, -0.5773502691896257, -0.5773502691896257], [-0.5773502691896257, -0.5773502691896257, 0.5773502691896257], [-0.5773502691896257, 0.5773502691896257, 0.5773502691896257], [0.5773502691896257, 0.5773502691896257, 0.5773502691896257], [0.5773502691896257, -0.5773502691896257, 0.5773502691896257], [-0.8164965809277261, -0.47140452079103173, -0.3333333333333335], [0.8164965809277261, -0.47140452079103173, -0.3333333333333335], [0.0, 1.281975124255709e-16, 1.0], [0.0, 0.9428090415820634, -0.33333333333333337]]

        # Float32 mixed mesh
        F1, V1 = cube(Float32, sqrt(Float32(3))/2)
        F2, V2 = tetrahedron(Float32, sqrt(Float32(3))/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        N = vertexnormal(F, V)
        @test N == Vec{3, Float32}[[-0.57735026, -0.57735026, -0.57735026], [-0.57735026, 0.57735026, -0.57735026], [0.57735026, 0.57735026, -0.57735026], [0.57735026, -0.57735026, -0.57735026], [-0.57735026, -0.57735026, 0.57735026], [-0.57735026, 0.57735026, 0.57735026], [0.57735026, 0.57735026, 0.57735026], [0.57735026, -0.57735026, 0.57735026], [-0.8164966, -0.47140458, -0.33333337], [0.8164966, -0.47140458, -0.33333337], [0.0, 0.0, 1.0], [0.0, 0.9428091, -0.33333334]]
    end
    @testset "Mesh" begin
        F, V = cube(1)
        NV = vertexnormal(GeometryBasics.Mesh(V, F))
        @test NV == Vec{3,Float64}[[-0.5773502691896257, -0.5773502691896257, -0.5773502691896257], [-0.5773502691896257, 0.5773502691896257, -0.5773502691896257], [0.5773502691896257, 0.5773502691896257, -0.5773502691896257], [0.5773502691896257, -0.5773502691896257, -0.5773502691896257], [-0.5773502691896257, -0.5773502691896257, 0.5773502691896257], [-0.5773502691896257, 0.5773502691896257, 0.5773502691896257], [0.5773502691896257, 0.5773502691896257, 0.5773502691896257], [0.5773502691896257, -0.5773502691896257, 0.5773502691896257]]
    end
end

@testset "edgelengths" begin
    @testset "Single face" begin
        f = QuadFace{Int}(1, 2, 3, 4)
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)

        @test edgelengths(f, V) == [1.0, 1.0, 1.0, 1.0] # Unit square
        @test edgelengths(f, V*pi) == pi .* [1.0, 1.0, 1.0, 1.0] # Scaled square
    end
    @testset "Single edge" begin
        e = LineFace{Int}(1, 2)
        V = Vector{Point{3,Float64}}(undef, 2)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        @test edgelengths(e, V) == 1.0
    end
    @testset "Vector containing single faces" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)

        @test edgelengths(F, V) == [1.0, 1.0, 1.0, 1.0] # Unit square
        @test edgelengths(F, V*pi) == pi .* [1.0, 1.0, 1.0, 1.0] # Scaled square
    end
    @testset "GeometryBasics LineFace edges" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        E = meshedges(F)
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)

        @test edgelengths(E, V) == [1.0, 1.0, 1.0, 1.0]
    end
    @testset "GeometryBasics LineFace edges" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        E = meshedges(F)
        V = Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(0.0, 0.0, 0.0)
        V[2] = Point{3,Float64}(1.0, 0.0, 0.0)
        V[3] = Point{3,Float64}(1.0, 1.0, 0.0)
        V[4] = Point{3,Float64}(0.0, 1.0, 0.0)

        @test edgelengths(E, V) == [1.0, 1.0, 1.0, 1.0]
    end
    @testset "Mixed mesh" begin
        # Float64 mixed mesh
        eps_level = 100.0 *eps(Float64)
        F1, V1 = cube(sqrt(3)/2)
        F2, V2 = tetrahedron(sqrt(3)/2/sqrt(2))
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        L = edgelengths(F, V)
        @test all(isapprox.(L, 1.0, atol=eps_level))

        # Float32 mixed mesh
        eps_level = 100.0 *eps(Float32)
        F1, V1 = cube(Float32, sqrt(Float32(3))/2)
        F2, V2 = tetrahedron(Float32, sqrt(3)/2/sqrt(2))
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        L = edgelengths(F, V)
        @test all(isapprox.(L, 1.0, atol=eps_level))
    end
    @testset "Mesh" begin
        F, V = cube(sqrt(3))
        @test edgelengths(GeometryBasics.Mesh(V, F)) == 2.0*ones(12)
    end
end

@testset "subtri" verbose = true begin
    eps_level = 1e-4
    F, V = platonicsolid(4, 1.0) # icosahedron with radius 1.0     
    n = 2

    @testset "Errors" begin
        @test_throws ArgumentError subtri(F, V, n; method=:wrong)
        @test_throws ArgumentError subtri(F, V, -1)
    end

    @testset "linear" begin
        Fn, Vn = subtri(F, V, 0)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subtri(F, V, n; method=:linear)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices

        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[0.0, -0.5257311121191336, -0.85065080835204],
            [-0.2628655560595668, 0.6881909602355868, 0.42532540417602], [0.0, -0.6881909602355868, -0.42532540417602],
            [0.1314327780297834, -0.7694208842938134, 0.21266270208801], [-0.21266270208801, 0.3942983340893502, 0.7694208842938134],
            [-0.63798810626403, 0.1314327780297834, -0.6069610361773602]], atol=eps_level)
    end

    @testset "Loop" begin
        Fn, Vn = subtri(F, V, 0; method=:Loop)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subtri(F, V, n; method=:Loop)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices

        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[-4.668111393312408e-18, -0.37854357368761526, -0.6124963684494119],
            [-0.22191241796362113, 0.5809742527544328, 0.3590618347908117], [0.0, -0.6134756030005282, -0.37014980570299627],
            [0.10988309631672716, -0.681387091313344, 0.19235522107345335], [-0.17398693193931355, 0.3182970619500977, 0.6225453022912995],
            [-0.5150154647544891, 0.10752983753681045, -0.4922839938894113]], atol=eps_level)
    end

    @testset "Loop, unconstrained boundary" begin
        # Example with boundary edges (extruded prism)
        r = 1.0
        nc = 3
        Vc = circlepoints(r, nc; dir=:acw)
        d = norm(Vc[1]-Vc[2])
        F, V = extrudecurve(Vc; extent=d, direction=:positive, num_steps=2, close_loop=true, face_type=:forwardslash)

        Fn, Vn = subtri(F, V, 0; method=:Loop, constrain_boundary=false)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subtri(F, V, n; method=:Loop, constrain_boundary=false)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices

        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[0.53125, -3.469446951953614e-17, 0.0], [0.22656249999999992, 0.39241776108982374, 0.8660254037844388], [0.43749999999999994, 0.21650635094610965, 0.4330127018922194], [0.2265625000000002, -0.39241776108982385, 1.2990381056766582], [0.53125, -3.469446951953614e-17, 1.2990381056766582], [0.4375000000000001, -0.2165063509461097, 1.7320508075688776]], atol=eps_level)
    end

    @testset "Loop, constrained boundary" begin
        # Example with boundary edges (extruded prism)
        r = 1.0
        nc = 3
        Vc = circlepoints(r, nc; dir=:acw)
        d = norm(Vc[1]-Vc[2])
        F, V = extrudecurve(Vc; extent=d, direction=:positive, num_steps=2, close_loop=true, face_type=:backslash)

        Fn, Vn = subtri(F, V, 0; method=:Loop, constrain_boundary=true)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subtri(F, V, n; method=:Loop, constrain_boundary=true)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices

        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [-0.2890625000000001, 0.5006709365628785, 0.8660254037844388], [0.2734374999999999, 0.39241776108982374, 0.4330127018922194], [-0.05468749999999976, -0.5277342304311424, 0.8660254037844388], [-0.1249999999999997, -0.6495190528383291, 1.7320508075688776], [0.6250000000000001, -0.2165063509461097, 1.7320508075688776]], atol=eps_level)
    end

    @testset "errors" begin
        r = 1.0
        nc = 3
        Vc = circlepoints(r, nc; dir=:acw)
        d = norm(Vc[1]-Vc[2])
        num_steps = -5
        @test_throws Exception extrudecurve(Vc; extent=d, direction=:positive, num_steps=num_steps, close_loop=true, face_type=:forwardslash)

        r = 1.0
        nc = 3
        Vc = circlepoints(r, nc; dir=:acw)
        d = norm(Vc[1]-Vc[2])
        num_steps = 2
        direction = :wrong
        @test_throws Exception extrudecurve(Vc; extent=d, direction=direction, num_steps=num_steps, close_loop=true, face_type=:forwardslash)
    end

end

@testset "subquad" verbose = true begin
    eps_level = 1e-4
    F, V = cube(1.0)
    n = 3

    @testset "Errors" begin
        @test_throws ArgumentError subquad(F, V, n; method=:wrong)
        @test_throws ArgumentError subquad(F, V, -1)
    end

    @testset "linear" begin
        Fn, Vn = subquad(F, V, 0; method=:linear)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subquad(F, V, n; method=:linear)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices
        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[-0.5773502691896258, -0.5773502691896258, -0.5773502691896258], [-0.2886751345948129, 0.5773502691896258, 0.2886751345948129], [0.2886751345948129, 0.4330127018922194, -0.5773502691896258], [-0.14433756729740646, 0.0, 0.5773502691896258], [0.14433756729740646, -0.4330127018922194, -0.5773502691896258], [-0.5773502691896258, -0.4330127018922194, -0.4330127018922194]], atol=eps_level)
    end

    @testset "Catmull_Clark" begin
        Fn, Vn = subquad(F, V, 0; method=:Catmull_Clark)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subquad(F, V, n; method=:Catmull_Clark)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices
        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[-0.2895661072324513, -0.2895661072324513, -0.2895661072324513], [-0.18414681640860342, 0.4257509268592806, 0.18414681640860342], [0.1760575853420767, 0.2654854834831565, -0.3878341245125987], [-0.09948266357130273, 0.0, 0.48187698248769556], [0.0907121516695506, -0.27702288306819944, -0.40782880343147404], [-0.35666748400458664, -0.25066958302055375, -0.25066958302055375]], atol=eps_level)
    end

    @testset "Catmull_Clark, unconstrained boundary" begin
        # Example with boundary edges (extruded prism)
        r = 1.0
        nc = 3
        Vc = circlepoints(r, nc; dir=:acw)
        d = norm(Vc[1]-Vc[2])
        F, V = extrudecurve(Vc; extent=d, direction=:positive, num_steps=2, close_loop=true, face_type=:quad)

        Fn, Vn = subquad(F, V, 0; method=:Catmull_Clark, constrain_boundary=false)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subquad(F, V, n; method=:Catmull_Clark, constrain_boundary=false)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices
        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[0.5078125, 3.2959746043559335e-17, 0.0], [-0.39453125, -0.2604842034820381, 1.7320508075688776], [0.09765624999999989, -0.4397785253592852, 0.4330127018922194], [0.2207031250000002, 0.38226902588922496, 1.0825317547305486], [-0.4296875, -0.13531646934131844, 0.2165063509461097], [-0.1484375000000001, -0.47360764269461486, 1.515544456622768]], atol=eps_level)
    end

    @testset "Catmull_Clark, constrained boundary" begin
        # Example with boundary edges (extruded prism)
        r = 1.0
        nc = 3
        Vc = circlepoints(r, nc; dir=:acw)
        d = norm(Vc[1]-Vc[2])
        F, V = extrudecurve(Vc; extent=d, direction=:positive, num_steps=2, close_loop=true, face_type=:quad)

        Fn, Vn = subquad(F, V, 0; method=:Catmull_Clark, constrain_boundary=true)
        @test Fn == F
        @test Vn == V

        Fn, Vn = subquad(F, V, n; method=:Catmull_Clark, constrain_boundary=true)
        ind = round.(Int, range(1, length(Vn), 6)) # Sample indices       
        @test eltype(F) == eltype(Fn)
        @test length(Fn) == 4^n*length(F)
        @test eltype(V) == eltype(Vn)
        @test isapprox(Vn[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [-0.5, -0.43301270189221924, 1.7320508075688776], [0.07897949218749989, -0.4936936811124668, 0.4330127018922194], [0.23168945312500022, 0.40129790439034785, 1.0825317547305486], [-0.482421875, -0.19620888054491178, 0.2165063509461097], [-0.25976562500000017, -0.6664336115059938, 1.515544456622768]], atol=eps_level)
    end

    @testset "directions" begin
        plateDim = [30.0, 30.0]
        plateElem = [3, 3]
        orientation = :up
        F, V, Eb, Cb = quadplate(plateDim, plateElem; orientation=orientation)
        Fn0, Vn0 = subquad(F, V, 1; method=:linear, direction=0)
        Fn1, Vn1 = subquad(F, V, 1; method=:linear, direction=1)
        Fn2, Vn2 = subquad(F, V, 1; method=:linear, direction=2)
        ind = round.(Int, range(1, length(Vn1), 6)) # Sample indices       

        @test length(Fn0) == 4*length(F)
        @test length(Fn1) == 2*length(F)
        @test length(Fn2) == 2*length(F)

        @test isapprox(Vn1[ind], Point{3,Float64}[[-15.0, -15.0, 0.0], [-15.0, 5.0, 0.0], [-10.0, -15.0, 0.0], [10.0, -5.0, 0.0], [15.0, -10.0, 0.0], [-15.0, 10.0, 0.0]], atol=eps_level)
        @test isapprox(Vn2[ind], Point{3,Float64}[[-15.0, -15.0, 0.0], [-15.0, 5.0, 0.0], [-10.0, -15.0, 0.0], [10.0, -5.0, 0.0], [15.0, -10.0, 0.0], [-15.0, 10.0, 0.0]], atol=eps_level)
    end

    @testset "errors" begin
        r = 1.0
        nc = 3
        Vc = circlepoints(r, nc; dir=:cw)
        d = norm(Vc[1]-Vc[2])
        direction = :wrong
        @test_throws Exception extrudecurve(Vc; extent=d, direction=direction, num_steps=2, close_loop=true, face_type=:quad)
    end
end

@testset "Comodo._pushtoradius" begin
    eps_level = 1e-6

    _, V = geosphere(3, 1.0) # Vector of points 
    v = deepcopy(V[1]) # Single point 

    r = 3.5
    Vn = Comodo._pushtoradius(V, r)
    vn = Comodo._pushtoradius(v, r)

    @test all(isapprox.(norm.(Vn), r, atol=eps_level = 1e-6))
    @test isapprox(norm(vn), r, atol=eps_level = 1e-6)
end

@testset "Comodo._pushtoradius!" begin
    eps_level = 1e-6

    _, V = geosphere(3, 1.0) # Vector of points 
    # v = deepcopy(V[1]) # Single point 

    r = 3.5
    Comodo._pushtoradius!(V, r)
    # Comodo._pushtoradius!(v,r)

    @test all(isapprox.(norm.(V), r, atol=eps_level = 1e-6))
    # @test isapprox(norm(v),r,atol=eps_level = 1e-6)
end

@testset "geosphere" begin
    eps_level = 1e-4
    r = 1.0
    n = 3

    F, V = geosphere(Float32, n, r)    
    @test V isa Vector{Point{3,Float32}}

    F, V = geosphere(n, r)
    ind = round.(Int, range(1, length(V), 6)) # Sample indices
    @test F isa Vector{TriangleFace{Int}}
    @test length(F) == 4^n*20    # 20 since the icosahedron is the start geometry
    @test V isa Vector{Point{3,Float64}}
    @test isapprox(V[ind], Point{3,Float64}[[0.0, -0.5257311121191336, -0.85065080835204],
        [-0.25989191300775444, -0.43388856455269487, 0.8626684804161864], [0.5133754412304479, 0.6465777917977317, 0.5642542117657715],
        [0.21302286564912973, -0.5712516591357086, -0.7926492292592814], [0.840177885327139, -0.5192584897281833, 0.15643446504023087],
        [-0.7838430424199713, 0.08108629344330351, -0.6156420208736807]], atol=eps_level)
    @test isapprox(norm.(V), fill(r, length(V))) # Test radii

    n = 4
    F, V = geosphere(n, r; method=:Loop)
    ind = round.(Int, range(1, length(V), 6)) # Sample indices
    @test F isa Vector{TriangleFace{Int}}
    @test length(F) == 4^n*20    # 20 since the icosahedron is the start geometry
    @test V isa Vector{Point{3,Float64}}
    V_true = Point{3,Float64}[[2.545820645877024e-18, -0.5257311121191336, -0.8506508083520399], [0.9876761238145257, 0.13653930829468125, -0.07650419424530518], [-0.2650128038205533, -0.9439540325795487, -0.196771436412852], [0.19531467334213626, -0.8698675244963651, 0.45297093527490284], [-0.22030556728004222, 0.665396606253752, 0.7132410626228752], [-0.8270273152493076, 0.0310097456068568, -0.561305812823028]]
    @test isapprox(V[ind], V_true, atol=eps_level)
    @test isapprox(norm.(V), fill(r, length(V))) # Test radii
end

@testset "hemisphere" begin
    eps_level = 1e-4
    r = 2.5

    @testset "errors" begin
        @test_throws Exception hemisphere(0, r; face_type=:wrong)
        @test_throws Exception hemisphere(-1, r)
    end

    @testset "triangles" begin
        # Smallest unrefined open
        n = 0
        # Check for type request
        F, V, C = hemisphere(Float32, n, r)        
        @test V isa Vector{Point{3,Float32}}
        
        # More detailed testing for Float64 (default)
        F, V, C = hemisphere(n, r; face_type=:tri)
        @test F isa Vector{TriangleFace{Int}}
        @test V isa Vector{Point{3,Float64}}

        @test length(F) == 40
        @test length(boundaryedges(F)) == 10
        ind = round.(Int, range(1, length(V), 6)) # Sample indices
        V_true = Point{3,Float64}[[-1.4694631307311825, -2.0225424859373686, 1.1102230246251565e-16], [-0.406149620291133, -1.2499999999999998, 2.1266270208801], [-1.720477400588967, 1.2499999999999998, 1.314327780297834], [1.4694631307311825, -2.0225424859373686, -1.1102230246251565e-16], [-2.23606797749979, 0.0, 1.118033988749895], [-0.6909830056250527, 2.1266270208801, 1.118033988749895]]
        @test isapprox(V[ind], V_true, atol=eps_level)
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1]

        # Smallest unrefined closed
        F, V, C = hemisphere(n, r; face_type=:tri, closed=true)
        @test F isa Vector{TriangleFace{Int}}
        @test V isa Vector{Point{3,Float64}}
        @test length(F) == 60
        @test length(boundaryedges(F)) == 0
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1, 2]

        # Linear refinement open
        n = 2
        F, V, C = hemisphere(n, r; face_type=:tri)
        @test F isa Vector{TriangleFace{Int}}
        @test V isa Vector{Point{3,Float64}}
        @test length(F) == 640
        @test length(boundaryedges(F)) == 40
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1]

        # Linear refinement closed
        n = 3
        F, V, C = hemisphere(n, r; face_type=:tri, closed=true)
        @test F isa Vector{TriangleFace{Int}}
        @test V isa Vector{Point{3,Float64}}
        @test length(F) == 3840
        @test length(boundaryedges(F)) == 0
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1, 2]
    end

    @testset "quads" begin
        # Smallest unrefined open
        n = 0
        F, V, C = hemisphere(n, r; face_type=:quad)
        @test F isa Vector{QuadFace{Int}}
        @test V isa Vector{Point{3,Float64}}
        @test length(F) == 12
        @test length(boundaryedges(F)) == 8
        ind = round.(Int, range(1, length(V), 6)) # Sample indices
        V_true = Point{3,Float64}[[1.4433756729740643, -1.4433756729740643, 1.4433756729740643], [0.0, -1.7677669529663689, 1.7677669529663689], [-1.4433756729740643, 1.4433756729740643, 1.4433756729740643], [1.4433756729740643, 1.4433756729740643, 1.4433756729740643], [-1.4433756729740643, -1.4433756729740643, 1.4433756729740643], [-1.7677669529663689, -1.7677669529663689, 0.0]]
        @test isapprox(V[ind], V_true, atol=eps_level)
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1]

        # Smallest unrefined closed
        F, V, C = hemisphere(n, r; face_type=:quad, closed=true)
        @test F isa Vector{QuadFace{Int}}
        @test V isa Vector{Point{3,Float64}}
        @test length(F) == 24
        @test length(boundaryedges(F)) == 0
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1, 2]

        # Linear refinement open
        n = 2
        F, V, C = hemisphere(n, r; face_type=:quad)
        @test F isa Vector{QuadFace{Int}}
        @test V isa Vector{Point{3,Float64}}
        @test length(F) == 192
        @test length(boundaryedges(F)) == 32
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1]

        # Linear refinement closed
        n = 3
        F, V, C = hemisphere(n, r; face_type=:quad, closed=true)
        @test F isa Vector{QuadFace{Int}}
        @test V isa Vector{Point{3,Float64}}
        @test length(F) == 1536
        @test length(boundaryedges(F)) == 0
        @test C isa Vector{Int}
        @test sort(unique(C)) == [1, 2]
    end

end

@testset "hexbox" verbose = true begin
    @testset "Single hex box" begin
        E, V, F, Fb, CFb_type = hexbox([1.0, 1.0, 1.0], [1, 1, 1])
        @test E == [[1, 2, 4, 3, 5, 6, 8, 7]]
        @test V == Point{3,Float64}[[-0.5, -0.5, -0.5], [0.5, -0.5, -0.5], [-0.5, 0.5, -0.5], [0.5, 0.5, -0.5], [-0.5, -0.5, 0.5], [0.5, -0.5, 0.5], [-0.5, 0.5, 0.5], [0.5, 0.5, 0.5]]
        @test F == QuadFace{Int}[[3, 4, 2, 1], [5, 6, 8, 7], [1, 2, 6, 5], [7, 8, 4, 3], [2, 4, 8, 6], [5, 7, 3, 1]]
        @test Fb == QuadFace{Int}[[3, 4, 2, 1], [5, 6, 8, 7], [1, 2, 6, 5], [7, 8, 4, 3], [2, 4, 8, 6], [5, 7, 3, 1]]
        @test CFb_type == [1, 2, 3, 4, 5, 6]

        E, V, F, Fb, CFb_type = hexbox(Float32, [1.0, 1.0, 1.0], [1, 1, 1])
        @test V isa Vector{Point{3,Float32}}
    end
    @testset "2x2x2 hex box" begin
        E, V, F, Fb, CFb_type = hexbox([1.0, 1.0, 1.0], [2, 2, 2])
        ind = round.(Int, range(1, length(V), 5))
        @test E[1] == [1, 2, 5, 4, 10, 11, 14, 13]
        @test length(E) == 8
        @test V[ind] == Point{3,Float64}[[-0.5, -0.5, -0.5], [0.0, 0.5, -0.5], [0.0, 0.0, 0.0], [0.0, -0.5, 0.5], [0.5, 0.5, 0.5]]
        @test length(V) == 27
        @test length(F) == 48
        @test length(Fb) == 24
        @test CFb_type == [1, 3, 6, 1, 3, 5, 1, 4, 6, 1, 4, 5, 2, 3, 6, 2, 3, 5, 2, 4, 6, 2, 4, 5]
    end
end

@testset "con_face_edge" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        con_F2E = con_face_edge(F)
        @test con_F2E == [[1, 2, 3]]

        con_F2E_2 = con_face_edge(F, E_uni, indReverse)
        @test con_F2E == con_F2E_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        con_F2E = con_face_edge(F)
        @test con_F2E == [[1, 2, 3, 4]]

        con_F2E_2 = con_face_edge(F, E_uni, indReverse)
        @test con_F2E == con_F2E_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        con_F2E = con_face_edge(F)
        @test con_F2E == [[1, 2, 4], [2, 3, 5]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        con_F2E = con_face_edge(F)
        @test con_F2E == [[1, 3, 2, 6], [2, 4, 5, 7]]
    end
end

@testset "con_edge_face" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        con_E2F = con_edge_face(F)
        @test con_E2F == fill([1], length(F[1]))

        con_E2F_2 = con_edge_face(F, E_uni, indReverse)
        @test con_E2F == con_E2F_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        con_E2F = con_edge_face(F)
        @test con_E2F == fill([1], length(F[1]))

        con_E2F_2 = con_edge_face(F, E_uni, indReverse)
        @test con_E2F == con_E2F_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        con_E2F = con_edge_face(F)
        @test con_E2F == [[1], [1, 2], [2], [1], [2]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        con_E2F = con_edge_face(F)
        @test con_E2F == [[1], [1, 2], [1], [2], [2], [1], [2]]
    end
end

@testset "con_face_face" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_E2F = con_edge_face(F)
        con_F2E = con_face_edge(F)


        con_F2F = con_face_face(F)
        @test con_F2F == [[]]

        con_F2F_2 = con_face_face(F, E_uni, indReverse, con_E2F, con_F2E)
        @test con_F2F == con_F2F_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_E2F = con_edge_face(F)
        con_F2E = con_face_edge(F)

        con_F2F = con_face_face(F)
        @test con_F2F == [[]]

        con_F2F_2 = con_face_face(F, E_uni, indReverse, con_E2F, con_F2E)
        @test con_F2F == con_F2F_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        con_F2F = con_face_face(F)
        @test con_F2F == [[2], [1]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        con_F2F = con_face_face(F)
        @test con_F2F == [[2], [1]]
    end
end

@testset "con_face_face_v" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]
        con_V2F = con_vertex_face(F, V)

        con_F2F = con_face_face_v(F)
        @test con_F2F == [[]]

        con_F2F_2 = con_face_face_v(F, V, con_V2F)
        @test con_F2F == con_F2F_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = [Point3{Float64}(rand(4)) for _ in 1:4]
        con_V2F = con_vertex_face(F, V)

        con_F2F = con_face_face_v(F)
        @test con_F2F == [[]]

        con_F2F_2 = con_face_face_v(F, V, con_V2F)
        @test con_F2F == con_F2F_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        con_F2F = con_face_face_v(F)
        @test con_F2F == [[2], [1]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        con_F2F = con_face_face_v(F)
        @test con_F2F == [[2], [1]]
    end
end

@testset "con_vertex_simplex" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]

        con_V2F = con_vertex_simplex(F)
        @test con_V2F == fill([1], length(F[1]))

        con_V2F_2 = con_vertex_simplex(F, V)
        @test con_V2F == con_V2F_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = [Point3{Float64}(rand(4)) for _ in 1:4]

        con_V2F = con_vertex_simplex(F)
        @test con_V2F == fill([1], length(F[1]))

        con_V2F_2 = con_vertex_simplex(F, V)
        @test con_V2F == con_V2F_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        con_V2F = con_vertex_simplex(F)
        @test con_V2F == [[1], [1, 2], [1, 2], [2]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        con_V2F = con_vertex_simplex(F)
        @test con_V2F == [[1], [1], [1, 2], [1, 2], [2], [2]]
    end
end

@testset "con_vertex_face" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]

        con_V2F = con_vertex_face(F)
        @test con_V2F == fill([1], length(F[1]))

        con_V2F_2 = con_vertex_face(F, V)
        @test con_V2F == con_V2F_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = [Point3{Float64}(rand(4)) for _ in 1:4]

        con_V2F = con_vertex_face(F)
        @test con_V2F == fill([1], length(F[1]))

        con_V2F_2 = con_vertex_face(F, V)
        @test con_V2F == con_V2F_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        con_V2F = con_vertex_face(F)
        @test con_V2F == [[1], [1, 2], [1, 2], [2]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        con_V2F = con_vertex_face(F)
        @test con_V2F == [[1], [1], [1, 2], [1, 2], [2], [2]]
    end
end

@testset "con_vertex_edge" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        E = meshedges(F)
        V = [Point3{Float64}(rand(3)) for _ in 1:3]

        con_V2E = con_vertex_edge(E)
        @test con_V2E == [[1, 3], [1, 2], [2, 3]]

        con_V2E_2 = con_vertex_edge(E, V)
        @test con_V2E == con_V2E_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        E = meshedges(F)
        V = [Point3{Float64}(rand(4)) for _ in 1:4]

        con_V2E = con_vertex_edge(E)
        @test con_V2E == [[1, 4], [1, 2], [2, 3], [3, 4]]

        con_V2E_2 = con_vertex_edge(E, V)
        @test con_V2E == con_V2E_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        E = meshedges(F)
        con_V2E = con_vertex_edge(E)
        @test con_V2E == [[1, 5], [1, 2, 3, 6], [2, 3, 4, 5], [4, 6]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        E = meshedges(F)
        con_V2E = con_vertex_edge(E)
        @test con_V2E == [[1, 7], [1, 3], [2, 3, 5, 8], [2, 4, 5, 7], [4, 6], [6, 8]]
    end
end

@testset "con_edge_edge" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_V2E = con_vertex_edge(E_uni)

        con_E2E = con_edge_edge(E_uni)
        @test con_E2E == [[3, 2], [1, 3], [2, 1]]

        con_E2E_2 = con_edge_edge(E_uni, con_V2E)
        @test con_E2E == con_E2E_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_V2E = con_vertex_edge(E_uni)

        con_E2E = con_edge_edge(E_uni)
        @test con_E2E == [[4, 2], [1, 3], [2, 4], [3, 1]]

        con_E2E_2 = con_edge_edge(E_uni, con_V2E)
        @test con_E2E == con_E2E_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_E2E = con_edge_edge(E_uni)
        @test con_E2E == [[4, 2, 5], [1, 5, 3, 4], [2, 4, 5], [2, 3, 1], [3, 1, 2]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_E2E = con_edge_edge(E_uni)
        @test con_E2E == [[6, 3], [3, 7, 4, 6], [1, 2, 7], [2, 6, 5], [4, 7], [2, 4, 1], [5, 2, 3]]
    end
end

@testset "con_vertex_vertex_f" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]
        con_V2F = con_vertex_face(F)

        con_V2V = con_vertex_vertex_f(F)
        @test con_V2V == [[2, 3], [1, 3], [1, 2]]

        con_V2V_2 = con_vertex_vertex_f(F, V, con_V2F)
        @test con_V2V == con_V2V_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = [Point3{Float64}(rand(4)) for _ in 1:4]
        con_V2F = con_vertex_face(F)

        con_V2V = con_vertex_vertex_f(F)
        @test con_V2V == [[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]]

        con_V2V_2 = con_vertex_vertex_f(F, V, con_V2F)
        @test con_V2V == con_V2V_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        con_V2V = con_vertex_vertex_f(F)
        @test con_V2V == [[2, 3], [1, 3, 4], [1, 2, 4], [2, 3]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        con_V2V = con_vertex_vertex_f(F)
        @test con_V2V == [[2, 3, 4], [1, 3, 4], [1, 2, 4, 5, 6], [1, 2, 3, 5, 6], [3, 4, 6], [3, 4, 5]]
    end
end

@testset "con_vertex_vertex" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_V2E = con_vertex_edge(E_uni)

        con_V2V = con_vertex_vertex(E)
        @test con_V2V == [[2, 3], [1, 3], [2, 1]]

        con_V2V_2 = con_vertex_vertex(E, V, con_V2E)
        @test con_V2V == con_V2V_2
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = [Point3{Float64}(rand(4)) for _ in 1:4]
        E = meshedges(F; unique_only=false)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        con_V2E = con_vertex_edge(E_uni)

        con_V2V = con_vertex_vertex(E)
        @test con_V2V == [[2, 4], [1, 3], [2, 4], [3, 1]]

        con_V2V_2 = con_vertex_vertex(E, V, con_V2E)
        @test con_V2V == con_V2V_2
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        E = meshedges(F; unique_only=false)
        con_V2V = con_vertex_vertex(E)
        @test con_V2V == [[2, 3], [1, 3, 4], [2, 4, 1], [3, 2]]
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        E = meshedges(F; unique_only=false)
        con_V2V = con_vertex_vertex(E)
        @test con_V2V == [[2, 4], [1, 3], [4, 2, 6], [3, 5, 1], [4, 6], [5, 3]]

        con_V2V = con_vertex_vertex(F)
        @test con_V2V == [[2, 4], [1, 3], [4, 2, 6], [3, 5, 1], [4, 6], [5, 3]]
    end

    @test isempty(con_vertex_vertex(Vector{LineFace{Int}}()))

end

@testset "meshconnectivity" verbose = true begin
    @testset "Single triangle" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        V = [Point3{Float64}(rand(3)) for _ in 1:3]

        # EDGE-VERTEX connectivity
        E = meshedges(F)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        # FACE-EDGE connectivity
        con_F2E = con_face_edge(F, E_uni, indReverse)

        # EDGE-FACE connectivity
        con_E2F = con_edge_face(F, E_uni)

        # FACE-FACE connectivity wrt edges
        con_F2F = con_face_face(F, E_uni, indReverse, con_E2F, con_F2E)

        # VERTEX-FACE connectivity
        con_V2F = con_vertex_face(F, V)

        # VERTEX-EDGE connectivity
        con_V2E = con_vertex_edge(E_uni, V)

        # EDGE-EDGE connectivity
        con_E2E = con_edge_edge(E_uni, con_V2E)

        # VERTEX-VERTEX connectivity wrt edges
        con_V2V = con_vertex_vertex(E_uni, V, con_V2E)

        # VERTEX-VERTEX connectivity wrt faces
        con_V2V_f = con_vertex_vertex_f(F, V, con_V2F)

        # FACE-FACE connectivity wrt vertices
        con_F2F_v = con_face_face_v(F, con_V2F)

        C = meshconnectivity(F, V)

        @test typeof(C) == ConnectivitySet{3}
        @test C.edge_vertex == E_uni
        @test C.edge_face == con_E2F
        @test C.edge_edge == con_E2E
        @test C.face_vertex == F
        @test C.face_edge == con_F2E
        @test C.face_face == con_F2F
        @test C.vertex_face == con_V2F
        @test C.vertex_vertex == con_V2V
        @test C.vertex_vertex_f == con_V2V_f
        @test C.face_face_v == con_F2F_v
    end

    @testset "Single quad" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = [Point3{Float64}(rand(4)) for _ in 1:4]

        # EDGE-VERTEX connectivity
        E = meshedges(F)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        # FACE-EDGE connectivity
        con_F2E = con_face_edge(F, E_uni, indReverse)

        # EDGE-FACE connectivity
        con_E2F = con_edge_face(F, E_uni)

        # FACE-FACE connectivity wrt edges
        con_F2F = con_face_face(F, E_uni, indReverse, con_E2F, con_F2E)

        # VERTEX-FACE connectivity
        con_V2F = con_vertex_face(F, V)

        # VERTEX-EDGE connectivity
        con_V2E = con_vertex_edge(E_uni, V)

        # EDGE-EDGE connectivity
        con_E2E = con_edge_edge(E_uni, con_V2E)

        # VERTEX-VERTEX connectivity wrt edges
        con_V2V = con_vertex_vertex(E_uni, V, con_V2E)

        # VERTEX-VERTEX connectivity wrt faces
        con_V2V_f = con_vertex_vertex_f(F, V, con_V2F)

        # FACE-FACE connectivity wrt vertices
        con_F2F_v = con_face_face_v(F, con_V2F)

        C = meshconnectivity(F, V)

        @test typeof(C) == ConnectivitySet{4}
        @test C.edge_vertex == E_uni
        @test C.edge_face == con_E2F
        @test C.edge_edge == con_E2E
        @test C.face_vertex == F
        @test C.face_edge == con_F2E
        @test C.face_face == con_F2F
        @test C.vertex_face == con_V2F
        @test C.vertex_vertex == con_V2V
        @test C.vertex_vertex_f == con_V2V_f
        @test C.face_face_v == con_F2F_v
    end

    @testset "Triangles" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        V = [Point3{Float64}(rand(4)) for _ in 1:4]

        # EDGE-VERTEX connectivity
        E = meshedges(F)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        # FACE-EDGE connectivity
        con_F2E = con_face_edge(F, E_uni, indReverse)

        # EDGE-FACE connectivity
        con_E2F = con_edge_face(F, E_uni)

        # FACE-FACE connectivity wrt edges
        con_F2F = con_face_face(F, E_uni, indReverse, con_E2F, con_F2E)

        # VERTEX-FACE connectivity
        con_V2F = con_vertex_face(F, V)

        # VERTEX-EDGE connectivity
        con_V2E = con_vertex_edge(E_uni, V)

        # EDGE-EDGE connectivity
        con_E2E = con_edge_edge(E_uni, con_V2E)

        # VERTEX-VERTEX connectivity wrt edges
        con_V2V = con_vertex_vertex(E_uni, V, con_V2E)

        # VERTEX-VERTEX connectivity wrt faces
        con_V2V_f = con_vertex_vertex_f(F, V, con_V2F)

        # FACE-FACE connectivity wrt vertices
        con_F2F_v = con_face_face_v(F, con_V2F)

        C = meshconnectivity(F, V)

        @test typeof(C) == ConnectivitySet{3}
        @test C.edge_vertex == E_uni
        @test C.edge_face == con_E2F
        @test C.edge_edge == con_E2E
        @test C.face_vertex == F
        @test C.face_edge == con_F2E
        @test C.face_face == con_F2F
        @test C.vertex_face == con_V2F
        @test C.vertex_vertex == con_V2V
        @test C.vertex_vertex_f == con_V2V_f
        @test C.face_face_v == con_F2F_v
    end

    @testset "Quads" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [3, 4, 5, 6]]
        V = [Point3{Float64}(rand(4)) for _ in 1:6]

        # EDGE-VERTEX connectivity
        E = meshedges(F)
        E_uni, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)

        # FACE-EDGE connectivity
        con_F2E = con_face_edge(F, E_uni, indReverse)

        # EDGE-FACE connectivity
        con_E2F = con_edge_face(F, E_uni)

        # FACE-FACE connectivity wrt edges
        con_F2F = con_face_face(F, E_uni, indReverse, con_E2F, con_F2E)

        # VERTEX-FACE connectivity
        con_V2F = con_vertex_face(F, V)

        # VERTEX-EDGE connectivity
        con_V2E = con_vertex_edge(E_uni, V)

        # EDGE-EDGE connectivity
        con_E2E = con_edge_edge(E_uni, con_V2E)

        # VERTEX-VERTEX connectivity wrt edges
        con_V2V = con_vertex_vertex(E_uni, V, con_V2E)

        # VERTEX-VERTEX connectivity wrt faces
        con_V2V_f = con_vertex_vertex_f(F, V, con_V2F)

        # FACE-FACE connectivity wrt vertices
        con_F2F_v = con_face_face_v(F, con_V2F)

        C = meshconnectivity(F, V)

        @test typeof(C) == ConnectivitySet{4}
        @test C.edge_vertex == E_uni
        @test C.edge_face == con_E2F
        @test C.edge_edge == con_E2E
        @test C.face_vertex == F
        @test C.face_edge == con_F2E
        @test C.face_face == con_F2F
        @test C.vertex_face == con_V2F
        @test C.vertex_vertex == con_V2V
        @test C.vertex_vertex_f == con_V2V_f
        @test C.face_face_v == con_F2F_v
    end
end

@testset "mergevertices" begin
    eps_level = 1e-4
    r = sqrt(3)
    F, V = cube(r)
    Fs, Vs = separate_vertices(F, V)
    Fm, Vm, indReverse = mergevertices(Fs, Vs; roundVertices=true)

    @test_throws ArgumentError mergevertices(Vs)

    @test V isa Vector{Point3{Float64}}
    @test length(Vm) == length(V)
    @test isapprox(Vm[1], [-1.0, -1.0, -1.0], atol=eps_level)
    @test [indReverse[f] for f in Fm] == Fs # Reverse mapping 
    @test Fm isa Vector{QuadFace{Int}} # Face type unaltered 
    @test length(Fm) == length(F) # Length is correct
    @test Fm[1] == [1, 2, 3, 4]

    Fm, Vm, indReverse = mergevertices(Fs, Vs; roundVertices=false)

    @test V isa Vector{Point3{Float64}}
    @test length(Vm) == length(V)
    @test isapprox(Vm[1], [-1.0, -1.0, -1.0], atol=eps_level)
    @test [indReverse[f] for f in Fm] == Fs # Reverse mapping 
    @test Fm isa Vector{QuadFace{Int}} # Face type unaltered 
    @test length(Fm) == length(F) # Length is correct
    @test Fm[1] == [1, 2, 3, 4]
end

@testset "indexmap and indexmap!" verbose = true begin
    F, V = geosphere(1, 1)
    p = pointspacingmean(F, V)
    Fs, V = separate_vertices(F, V)
    Vm, indUni, indMap = mergevertices(V; pointSpacing=p)
    Fm = indexmap(Fs, indMap)
    indexmap!(Fs, indMap)
    @test Fm == Fs
    @test length(Vm) == maximum(reduce(vcat, Fm))
    @test length(Vm) == maximum(reduce(vcat, Fs))
end

@testset "smoothmesh_laplacian" verbose = true begin

    eps_level = 1e-4
    F, V = tetrahedron(1.0)
    F, V = subtri(F, V, 3)

    ind = round.(Int, range(1, length(V), 5))

    @testset "errors" begin
        λ = -0.5 # Laplacian smoothing parameter
        n = 10 # Number of iterations 
        @test_throws ArgumentError smoothmesh_laplacian(F, V, n, λ)

        λ = 0.5 # Laplacian smoothing parameter
        n = -3 # Number of iterations 
        @test_throws ArgumentError smoothmesh_laplacian(F, V, n, λ)

        # Out of range indices in F
        @test_throws ErrorException smoothmesh_laplacian([TriangleFace{Int}(-1, 100, 200)], V)
    end

    @testset "n=0" begin
        λ = 0.5 # Laplacian smoothing parameter
        n = 0 # Number of iterations 
        @test V == smoothmesh_laplacian(F, V, n, λ)
    end

    @testset "Unconstrained smoothing" begin
        λ = 0.5 # Laplacian smoothing parameter
        n = 10 # Number of iterations 
        Vs = smoothmesh_laplacian(F, V, n, λ)

        @test length(V) == length(Vs)
        @test isapprox(Vs[ind], Point3{Float64}[[-0.5267934833030736, -0.3041443593923703, -0.21506253898598338],
            [0.443754269985866, -0.2562016472303856, -0.07946007147312682],
            [-0.08493319468029126, 0.11913157297777958, 0.4220011641990833],
            [-6.987080667128806e-19, 0.1939578299475715, 0.3708898233176402],
            [-0.022334842065796563, -0.012895027078995421, 0.6087149725933829]],
            atol=eps_level)
    end

    @testset "Constrained smoothing" begin
        λ = 0.5 # Laplacian smoothing parameter
        n = 10 # Number of iterations 
        Vs = smoothmesh_laplacian(F, V, n, λ; constrained_points=[5])

        @test Vs[5] == V[5]
        @test length(V) == length(Vs)
        @test isapprox(Vs[ind], Point3{Float64}[[-0.5267934833030736, -0.3045704088157244, -0.21536380142235773],
            [0.443754269985866, -0.2568254964220775, -0.07990119946700998],
            [-0.08493319468029126, 0.11913135061947012, 0.4220010069680148],
            [-6.987080667128806e-19, 0.19395781755288108, 0.3708898145532705],
            [-0.022334842065796563, -0.012895869445908863, 0.6087143769500261]], atol=eps_level)
    end

    @testset "Distance threshold termination" begin
        r = pi
        F, V = tridisc(r, 3)
        E = boundaryedges(F)
        indBoundary = unique(reduce(vcat, E))

        λ = 0.5 # Laplacian smoothing parameter
        n = 5000 # Max number of iterations         
        tolDist = 0.1 # Distance tolerance for stopping
        Vs = smoothmesh_laplacian(F, V, n, λ; tolDist=tolDist, constrained_points=indBoundary)
        ind = round.(Int, range(1, length(Vs), 5))
        V_true = Point{3,Float64}[[3.141592653589793, 2.9513536059977776e-17, 0.0], [0.8533580190669456, 5.815655877836405e-19, 0.0], [0.8562507552169287, -0.7406980787974596, 0.0], [1.9354916522831087, -0.3812138821440204, 0.0], [1.9124804331626213, -2.492393025559867, 0.0]]
        @test length(V) == length(Vs)
        @test isapprox(Vs[ind], V_true, atol=eps_level)
    end
end

@testset "smoothmesh_hc" verbose = true begin
    eps_level = 1e-4
    F, V = tetrahedron(1.0)
    F, V = subtri(F, V, 3)

    ind = round.(Int, range(1, length(V), 5))

    @testset "errors" begin
        n=10
        α=-0.1
        β=0.5
        @test_throws ArgumentError smoothmesh_hc(F, V, n, α, β)

        n=10
        α=0.1
        β=-0.5
        @test_throws ArgumentError smoothmesh_hc(F, V, n, α, β)

        n=-3
        α=0.1
        β=0.5
        @test_throws ArgumentError smoothmesh_hc(F, V, n, α, β)

        # Out of range indices in F
        @test_throws ErrorException smoothmesh_hc([TriangleFace{Int}(-1, 100, 200)], V)

    end

    @testset "n=0" begin
        n=0
        α=0.1
        β=0.5
        @test V == smoothmesh_hc(F, V, n, α, β)
    end

    @testset "Unconstrained smoothing" begin
        n=10
        α=0.1
        β=0.5
        Vs = smoothmesh_hc(F, V, n, α, β)

        @test length(V) == length(Vs)
        @test isapprox(Vs[ind], Point3{Float64}[[-0.717172128187643, -0.4140595212644323, -0.2927842953009355],
            [0.5758586318390522, -0.3324721361074463, -0.0620203220858017],
            [-0.11011137811964947, 0.17615457164191245, 0.521908672591213],
            [-8.683563963552147e-19, 0.2903204379104125, 0.4677777851758052],
            [-0.04381485137375324, -0.025296516235139878, 0.8068035332217547]], atol=eps_level)
    end

    @testset "Constrained smoothing" begin
        n=10
        α=0.1
        β=0.5
        Vs = smoothmesh_hc(F, V, n, α, β; constrained_points=[5])

        @test Vs[5] == V[5]

        @test length(V) == length(Vs)
        @test isapprox(Vs[ind], Point3{Float64}[[-0.717172128187643, -0.4136411138967243, -0.29248843661393087],
            [0.5758586318390522, -0.33191585522870704, -0.061626972104200775],
            [-0.11011137811964947, 0.17615378734209927, 0.5219081180074967],
            [-8.683563963552147e-19, 0.2903235073180716, 0.46777995557477525],
            [-0.04381485137375324, -0.025308290081523535, 0.8067952078551363]], atol=eps_level)
    end

    @testset "Distance threshold termination" begin
        n=1000
        α=0.1
        β=0.5
        tolDist=1e-2
        Vs = smoothmesh_hc(F, V, n, α, β; tolDist=tolDist)

        @test length(V) == length(Vs)
        @test isapprox(Vs[ind], Point3{Float64}[[-0.7077940615748582, -0.40864509198106286, -0.28895571563840994],
            [0.5726730482498883, -0.3306329385647165, -0.06830402485575475],
            [-0.10900177329770618, 0.17092653723203155, 0.5232535614837974],
            [-2.4395652898844805e-18, 0.2818887131438471, 0.4682163057073023],
            [-0.04159517654997694, -0.024014986378119194, 0.7989425080429475]], atol=eps_level)
    end

end

@testset "quadplate" begin
    eps_level = 1e-4

    plateDim = [5, 5]
    plateElem = [4, 3]

    # Test Float32
    F, V, Eb, Cb = quadplate(Float32, plateDim, plateElem)
    @test isa(V, Vector{Point{3, Float32}})

    # Test Float64 (default)
    F, V, Eb, Cb = quadplate(plateDim, plateElem)

    Ebb = boundaryedges(F)

    @test V isa Vector{Point3{Float64}}
    @test length(V) == prod(plateElem .+ 1)
    @test isapprox(V, Point3{Float64}[[-2.5, -2.5, 0.0], [-1.25, -2.5, 0.0], [0.0, -2.5, 0.0], [1.25, -2.5, 0.0], [2.5, -2.5, 0.0], [-2.5, -0.8333333333333334, 0.0], [-1.25, -0.8333333333333334, 0.0], [0.0, -0.8333333333333334, 0.0], [1.25, -0.8333333333333334, 0.0], [2.5, -0.8333333333333334, 0.0], [-2.5, 0.8333333333333334, 0.0], [-1.25, 0.8333333333333334, 0.0], [0.0, 0.8333333333333334, 0.0], [1.25, 0.8333333333333334, 0.0], [2.5, 0.8333333333333334, 0.0], [-2.5, 2.5, 0.0], [-1.25, 2.5, 0.0], [0.0, 2.5, 0.0], [1.25, 2.5, 0.0], [2.5, 2.5, 0.0]], atol=eps_level)
    @test F isa Vector{QuadFace{Int}}
    @test length(F) == prod(plateElem)
    @test F[1] == [1, 2, 7, 6]
    @test length(Eb) == length(Ebb)

    F, V, Eb, Cb = quadplate(plateDim, plateElem; orientation=:down)
    @test F[1] == [6, 7, 2, 1]

    @testset "Errors" begin
        @test_throws ArgumentError quadplate(plateDim, plateElem; orientation=:wrong)
    end
end

@testset "triplate" begin
    eps_level = 1e-6

    plateDim = [15.0, 10.0]
    pointSpacing = 2.5

    F, V = triplate(plateDim, pointSpacing; orientation=:up)
    ind = round.(Int, range(1, length(V), 6))

    @test V isa Vector{Point3{Float64}}
    @test isapprox(V[ind], Point{3,Float64}[[-7.5, -5.0, 0.0], [-4.375, -3.0, 0.0], [-3.125, -1.0, 0.0], [3.125, 1.0, 0.0], [4.375, 3.0, 0.0], [7.5, 5.0, 0.0]], atol=eps_level)
    @test F isa Vector{TriangleFace{Int}}
    @test isapprox(minp(V), [-plateDim[1]/2.0, -plateDim[2]/2.0, 0.0], atol=eps_level)
    @test isapprox(maxp(V), [plateDim[1]/2.0, plateDim[2]/2.0, 0.0], atol=eps_level)

    # Check orientation 
    F, V = triplate(plateDim, pointSpacing; orientation=:up)
    @test isapprox(sum(facenormal(F, V) .- Vec{3,Float64}(0.0, 0.0, 1.0)), Vec{3,Float64}(0.0, 0.0, 0.0), atol=eps_level)
    F, V = triplate(plateDim, pointSpacing; orientation=:down)
    @test isapprox(sum(facenormal(F, V) .- Vec{3,Float64}(0.0, 0.0, -1.0)), Vec{3,Float64}(0.0, 0.0, 0.0), atol=eps_level)

    # Exporting boundary edges 
    F, V, Eb, Cb = triplate(plateDim, pointSpacing; return_boundary_edges=Val(true))
    @test Eb isa Vector{LineFace{Int}}
    @test Cb isa Vector{Int}
    @test length(Cb) == length(Eb)

    # Check errors
    @test_throws Exception triplate(plateDim, pointSpacing; orientation=:wrong)
end

@testset "quaddisc" begin
    eps_level = 1e-4

    r = 2.5

    # Unrefined
    n = 0
    _, V = quaddisc(Float32, r, n; method=:linear, orientation=:up)
    @test V isa Vector{Point{3, Float32}}

    F, V = quaddisc(r, n; method=:linear, orientation=:up)
    V_true = Point{3,Float64}[[2.5, 0.0, 0.0], [1.7677669529663689, 1.7677669529663687, 0.0], [1.5308084989341916e-16, 2.5, 0.0], [-1.7677669529663687, 1.7677669529663689, 0.0], [-2.5, 3.061616997868383e-16, 0.0], [-1.7677669529663693, -1.7677669529663687, 0.0], [-4.592425496802574e-16, -2.5, 0.0], [1.7677669529663684, -1.7677669529663693, 0.0], [1.25, 0.0, 0.0], [0.8838834764831844, 0.8838834764831843, 0.0], [7.654042494670958e-17, 1.25, 0.0], [-0.8838834764831843, 0.8838834764831844, 0.0], [-1.25, 1.5308084989341916e-16, 0.0], [-0.8838834764831847, -0.8838834764831843, 0.0], [-2.296212748401287e-16, -1.25, 0.0], [0.8838834764831842, -0.8838834764831847, 0.0], [0.0, 0.0, 0.0]]
    nf_zero = length(F)
    @test V isa Vector{Point{3, Float64}}
    @test F isa Vector{QuadFace{Int}}
    @test isapprox(V, V_true, atol=eps_level)
    @test isapprox(r, maximum(norm.(V)), atol=eps_level)

    # Refined 
    n = 3
    F, V = quaddisc(r, n; method=:linear, orientation=:up)
    @test length(F) == nf_zero*4^n

    # Orientation 
    F, V = quaddisc(r, n; method=:Catmull_Clark, orientation=:up)
    @test isapprox(sum(facenormal(F, V) .- Vec{3,Float64}(0.0, 0.0, 1.0)), Vec{3,Float64}(0.0, 0.0, 0.0), atol=eps_level)
    F, V = quaddisc(r, n; method=:Catmull_Clark, orientation=:down)
    @test isapprox(sum(facenormal(F, V) .- Vec{3,Float64}(0.0, 0.0, -1.0)), Vec{3,Float64}(0.0, 0.0, 0.0), atol=eps_level)

    # Check errors
    @test_throws Exception quaddisc(r, n; method=:Catmull_Clark, orientation=:wrong)
end

@testset "subquadsphere" begin
    eps_level = 1e-4

    @testset "cube" begin
        # Test cube case with no refinement
        r = 1.5
        F, V, C = subquadsphere(0, r)
        @test length(V) == 8
        @test length(F) == 6
        @test isapprox(norm.(V), fill(r, length(V)), atol=eps_level)
        @test length(unique(C)) == 6

        # Test 1-step refinement (uses linear subdivision)
        r = 2.0
        F, V, C = subquadsphere(1, r)
        @test length(V) == 8+3*4+6
        @test length(F) == 6*4
        @test isapprox(norm.(V), fill(r, length(V)), atol=eps_level)
        @test length(unique(C)) == 6

        # Test >1 step refinement 
        r = 1.0
        n = 3
        F, V, C = subquadsphere(n, r)
        ind = round.(Int, range(1, length(V), 6))
        V_true = Point{3,Float64}[[-0.5773502691896258, -0.5773502691896257, -0.5773502691896257], [-0.3694576301676106, 0.8526441925104903, 0.3694576301676106], [0.3546415409651608, 0.5281590848186655, -0.7715421949222], [-0.19905462210160246, 0.0, 0.9799883965741574], [0.18400808576774796, -0.5502420980049302, -0.8144781506923449], [-0.7069729972680836, -0.5000945816212081, -0.5000945816212081]]
        @test V isa Vector{Point3{Float64}}
        @test length(V) == 386
        @test isapprox(V[ind], V_true, atol=eps_level)
        @test F isa Vector{QuadFace{Int}}
        @test length(F) == 384
        @test F[1] == [1, 99, 291, 284]
        @test length(unique(C)) == 6

        F, V, C = subquadsphere(Float32, n, r)
        @test V isa Vector{Point{3, Float32}}
    end

    @testset "rhombicdodecahedron" begin
        # Test cube case with no refinement
        r = 1.5
        n = 0
        F, V, C = subquadsphere(n, r; template=:rhombicdodecahedron)

        @test length(V) == 14
        @test length(F) == 12
        @test isapprox(norm.(V), fill(r, length(V)), atol=eps_level)
        @test length(unique(C)) == 12

        # Test refined version 
        r = 1.5
        n = 3
        F, V, C = subquadsphere(n, r; template=:rhombicdodecahedron)

        @test length(F) == 12*4^n
        @test isapprox(norm.(V), fill(r, length(V)), atol=eps_level)
        @test length(unique(C)) == 12

        F, V, C = subquadsphere(Float32, n, r; template=:rhombicdodecahedron)
        @test V isa Vector{Point{3, Float32}}
    end

    # Check errors
    r = 1.5
    n = 0
    @test_throws Exception subquadsphere(n, r; template=:wrong)
end

@testset "simplex2vertexdata" verbose = true begin
    eps_level = 1e-4

    # Single face/element
    F1 = QuadFace{Int}[[1, 2, 3, 4]]
    V1 = [Point3(rand(3)) for _=1:length(F1[1])]

    # A quad mesh featuring a variation in terms of face areas and vertex connectivity 
    Fq, Vq = cube(1.0)
    Fq, Vq = subquad(Fq, Vq, 1; method=:Catmull_Clark)

    # A triangle mesh featuring a variation in terms of face areas and vertex connectivity 
    Ft, Vt = tetrahedron(1.0)
    Ft, Vt = subtri(Ft, Vt, 1; method=:Loop)

    # A hexahedral mesh 
    Eh, Vh, _, _, _ = hexbox([1.0, 1.0, 1.0], [2, 2, 2])

    # Edges 
    Lq = meshedges(Fq)

    @testset "Errors" begin
        DF = [1.0] # Face data 
        @test_throws ArgumentError simplex2vertexdata(F1, DF, nothing; weighting=:size)
        @test_throws ArgumentError simplex2vertexdata(F1, DF, V1; weighting=:wrong)
    end

    @testset "Vector Float64 data, weighting=:none" begin
        # Single element
        DF = [1.0] # Face data 
        DV = simplex2vertexdata(F1, DF, V1; weighting=:none)
        @test isapprox(DV, ones(Float64, length(F1[1])), atol=eps_level)

        # Single element extra point
        DF = [1.0] # Face data 
        V1_extra = deepcopy(V1)
        push!(V1_extra, V1[1]) # add additional point
        DV = simplex2vertexdata(F1, DF, V1_extra; weighting=:none)
        @test isapprox(DV[1:4], ones(Float64, length(F1[1])), atol=eps_level)
        @test isnan(DV[end])

        # Quads
        DF = collect(Float64, 1:length(Fq)) # Face data (here face numbers)       
        DV = simplex2vertexdata(Fq, DF, Vq; weighting=:none)
        D_true = [13.333333333333334, 15.666666666666666, 17.333333333333332, 19.0, 11.666666666666666, 10.0, 7.666666666666667, 5.333333333333333, 12.5, 6.5, 8.5, 9.0, 13.0, 14.5, 13.5, 13.5, 13.0, 14.0, 18.0, 14.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0]
        @test isapprox(DV, D_true, atol=eps_level)

        # Triangles
        DF = collect(Float64, 1:length(Ft)) # Face data (here face numbers)      
        DV = simplex2vertexdata(Ft, DF, Vt; weighting=:none)
        D_true = [10.333333333333334, 11.333333333333334, 13.333333333333334, 7.0, 6.833333333333333, 7.166666666666667, 8.166666666666666, 7.666666666666667, 8.666666666666666, 8.5]
        @test isapprox(DV, D_true, atol=eps_level)

        # Hexahedral elements
        DF = collect(Float64, 1:length(Eh)) # Face data (here face numbers)
        DV = simplex2vertexdata(Eh, DF, Vh; weighting=:none)
        D_true = [1.0, 1.5, 2.0, 2.0, 2.5, 3.0, 3.0, 3.5, 4.0, 3.0, 3.5, 4.0, 4.0, 4.5, 5.0, 5.0, 5.5, 6.0, 5.0, 5.5, 6.0, 6.0, 6.5, 7.0, 7.0, 7.5, 8.0]
        @test isapprox(DV, D_true, atol=eps_level)

        # Edges
        DF = collect(Float64, 1:length(Lq))
        DV = simplex2vertexdata(Lq, DF, Vq; weighting=:none)
        D_true = [57.333333333333336, 51.666666666666664, 61.333333333333336, 71.0, 47.666666666666664, 38.0, 27.666666666666668, 33.333333333333336, 48.5, 30.5, 44.5, 33.0, 49.0, 50.5, 49.5, 49.5, 49.0, 50.0, 66.0, 62.0, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0]
        @test isapprox(DV, D_true, atol=eps_level)
    end

    @testset "Vector Float64 data, weighting=:size" begin
        # Single element
        DF = [1.0] # Face data 
        DV = simplex2vertexdata(F1, DF, V1; weighting=:size)
        D_true = [1.0, 1.0, 1.0, 1.0]
        @test isapprox(DV, D_true, atol=eps_level)

        # Quads
        DF = collect(Float64, 1:length(Fq)) # Face data (here face numbers)
        DV = simplex2vertexdata(Fq, DF, Vq; weighting=:size)
        D_true = [13.333333333333332, 15.666666666666666, 17.333333333333336, 19.0, 11.666666666666666, 10.0, 7.666666666666667, 5.333333333333333, 12.500000000000002, 6.500000000000001, 8.5, 9.0, 13.000000000000002, 14.5, 13.5, 13.5, 13.000000000000002, 14.0, 18.0, 14.0, 10.0, 10.999999999999998, 12.000000000000002, 13.000000000000002, 14.0, 15.0]
        @test isapprox(DV, D_true, atol=eps_level)

        # Triangles
        DF = collect(Float64, 1:length(Ft)) # Face data (here face numbers)
        DV = simplex2vertexdata(Ft, DF, Vt; weighting=:size)
        D_true = [10.333333333333334, 11.333333333333334, 13.333333333333336, 6.999999999999999, 5.095917942265425, 5.646428199482246, 6.646428199482247, 6.146428199482247, 6.49489742783178, 6.545407685048602]
        @test isapprox(DV, D_true, atol=eps_level)

        # Hexahedral elements
        DF = collect(Float64, 1:length(Eh)) # Face data (here face numbers)
        DV = simplex2vertexdata(Eh, DF, Vh; weighting=:size)
        D_true = [1.0, 1.5, 2.0, 2.0, 2.5, 3.0, 3.0, 3.5, 4.0, 3.0, 3.5, 4.0, 4.0, 4.5, 5.0, 5.0, 5.5, 6.0, 5.0, 5.5, 6.0, 6.0, 6.5, 7.0, 7.0, 7.5, 8.0]
        @test isapprox(DV, D_true, atol=eps_level)

        # Edges
        DF = collect(Float64, 1:length(Lq))
        DV = simplex2vertexdata(Lq, DF, Vq; weighting=:size)
        D_true = [57.333333333333336, 51.66666666666667, 61.33333333333334, 71.00000000000001, 47.66666666666667, 38.0, 27.66666666666667, 33.333333333333336, 49.952151114031956, 33.404302228063905, 44.50000000000001, 34.452151114031956, 50.452151114031956, 50.500000000000014, 48.04784888596805, 48.04784888596806, 47.54784888596806, 48.54784888596805, 66.0, 60.54784888596806, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0]
        @test isapprox(DV, D_true, atol=eps_level)
    end

    @testset "Vector of Vector Float64 data, weighting=:none" begin
        # Single element
        DF = [[1.0, 2.0, π]] # Face data 
        DV = simplex2vertexdata(F1, DF, V1; weighting=:none)
        @test isapprox(DV, repeat(DF, length(V1)), atol=eps_level)

        # Quads
        DF = [i .* [1.0, 2.0, 3.0] for i in eachindex(Fq)] # Vector data for each face
        DV = simplex2vertexdata(Fq, DF, Vq; weighting=:none)
        D_true = [[13.333333333333334, 26.666666666666668, 40.0], [15.666666666666666, 31.333333333333332, 47.0], [17.333333333333332, 34.666666666666664, 52.0], [19.0, 38.0, 57.0], [11.666666666666666, 23.333333333333332, 35.0], [10.0, 20.0, 30.0], [7.666666666666667, 15.333333333333334, 23.0], [5.333333333333333, 10.666666666666666, 16.0], [12.5, 25.0, 37.5], [6.5, 13.0, 19.5], [8.5, 17.0, 25.5], [9.0, 18.0, 27.0], [13.0, 26.0, 39.0], [14.5, 29.0, 43.5], [13.5, 27.0, 40.5], [13.5, 27.0, 40.5], [13.0, 26.0, 39.0], [14.0, 28.0, 42.0], [18.0, 36.0, 54.0], [14.0, 28.0, 42.0], [10.0, 20.0, 30.0], [11.0, 22.0, 33.0], [12.0, 24.0, 36.0], [13.0, 26.0, 39.0], [14.0, 28.0, 42.0], [15.0, 30.0, 45.0]]
        @test isapprox(DV, D_true, atol=eps_level)

        # Triangles
        DF = [i .* [1.0, 2.0, 3.0] for i in eachindex(Ft)] # Vector data for each face
        DV = simplex2vertexdata(Ft, DF, Vt; weighting=:none)
        D_true = [[10.333333333333334, 20.666666666666668, 31.0], [11.333333333333334, 22.666666666666668, 34.0], [13.333333333333334, 26.666666666666668, 40.0], [7.0, 14.0, 21.0], [6.833333333333333, 13.666666666666666, 20.5], [7.166666666666667, 14.333333333333334, 21.5], [8.166666666666666, 16.333333333333332, 24.5], [7.666666666666667, 15.333333333333334, 23.0], [8.666666666666666, 17.333333333333332, 26.0], [8.5, 17.0, 25.5]]
        @test isapprox(DV, D_true, atol=eps_level)

        # Hexahedral elements
        DF = [i .* [1.0, 2.0, 3.0] for i in eachindex(Eh)] # Vector data for each face
        DV = simplex2vertexdata(Eh, DF, Vh; weighting=:none)
        D_true = [[1.0, 2.0, 3.0], [1.5, 3.0, 4.5], [2.0, 4.0, 6.0], [2.0, 4.0, 6.0], [2.5, 5.0, 7.5], [3.0, 6.0, 9.0], [3.0, 6.0, 9.0], [3.5, 7.0, 10.5], [4.0, 8.0, 12.0], [3.0, 6.0, 9.0], [3.5, 7.0, 10.5], [4.0, 8.0, 12.0], [4.0, 8.0, 12.0], [4.5, 9.0, 13.5], [5.0, 10.0, 15.0], [5.0, 10.0, 15.0], [5.5, 11.0, 16.5], [6.0, 12.0, 18.0], [5.0, 10.0, 15.0], [5.5, 11.0, 16.5], [6.0, 12.0, 18.0], [6.0, 12.0, 18.0], [6.5, 13.0, 19.5], [7.0, 14.0, 21.0], [7.0, 14.0, 21.0], [7.5, 15.0, 22.5], [8.0, 16.0, 24.0]]
        @test isapprox(DV, D_true, atol=eps_level)
    end

    @testset "Vector of Matrix Float64 data, weighting=:none" begin
        # Single element
        DF = [[1.0 2.0 3.0; 4.0 5.0 6.0]] # Face data 
        DV = simplex2vertexdata(F1, DF, V1; weighting=:none)
        @test isapprox(DV, repeat(DF, length(V1)), atol=eps_level)

        # Quads
        DF = [i .* [1.0 2.0 3.0; 4.0 5.0 6.0] for i in eachindex(Fq)] # Matrix data for each face
        DV = simplex2vertexdata(Fq, DF, Vq; weighting=:size)
        ind = round.(Int, range(1, length(DV), 6))
        D_true = [[13.333333333333332 26.666666666666664 40.0; 53.33333333333333 66.66666666666667 80.0], [10.0 20.0 30.0; 40.0 50.0 60.0], [8.5 17.0 25.500000000000004; 34.0 42.49999999999999 51.00000000000001], [13.5 27.0 40.5; 54.0 67.5 81.0], [10.0 20.0 30.0; 40.0 49.99999999999999 60.0], [15.0 30.0 45.0; 60.0 75.0 90.0]]
        @test isapprox(DV[ind], D_true, atol=eps_level)

        # Triangles
        DF = [i .* [1.0 2.0 3.0; 4.0 5.0 6.0] for i in eachindex(Ft)] # Matrix data for each face
        DV = simplex2vertexdata(Ft, DF, Vt; weighting=:none)
        ind = round.(Int, range(1, length(DV), 6))
        D_true = [[10.333333333333334 20.666666666666668 31.0; 41.333333333333336 51.666666666666664 62.0], [13.333333333333334 26.666666666666668 40.0; 53.333333333333336 66.66666666666667 80.0], [6.833333333333333 13.666666666666666 20.5; 27.333333333333332 34.166666666666664 41.0], [7.166666666666667 14.333333333333334 21.5; 28.666666666666668 35.833333333333336 43.0], [7.666666666666667 15.333333333333334 23.0; 30.666666666666668 38.333333333333336 46.0], [8.5 17.0 25.5; 34.0 42.5 51.0]]
        @test isapprox(DV[ind], D_true, atol=eps_level)

        # Hexahedral elements
        DF = [i .* [1.0 2.0 3.0; 4.0 5.0 6.0] for i in eachindex(Eh)] # Matrix data for each face
        DV = simplex2vertexdata(Eh, DF, Vh; weighting=:none)
        ind = round.(Int, range(1, length(DV), 6))
        D_true = [[1.0 2.0 3.0; 4.0 5.0 6.0], [3.0 6.0 9.0; 12.0 15.0 18.0], [3.5 7.0 10.5; 14.0 17.5 21.0], [5.5 11.0 16.5; 22.0 27.5 33.0], [6.0 12.0 18.0; 24.0 30.0 36.0], [8.0 16.0 24.0; 32.0 40.0 48.0]]
        @test isapprox(DV[ind], D_true, atol=eps_level)
    end
end

@testset "vertex2simplexdata" verbose = true begin
    eps_level = 1e-4

    # Single face/element
    F1 = [NgonFace{6,Int}(1, 2, 3, 4, 5, 6)]
    V1 = [Point3(rand(3)) for _=1:length(F1[1])]

    # A quad mesh featuring a variation in terms of face areas and vertex connectivity 
    Fq, Vq = cube(1.0)
    Fq, Vq = subquad(Fq, Vq, 1; method=:Catmull_Clark)

    # A triangle mesh featuring a variation in terms of face areas and vertex connectivity 
    Ft, Vt = tetrahedron(1.0)
    Ft, Vt = subtri(Ft, Vt, 1; method=:Loop)

    # A hexahedral mesh 
    Eh, Vh, _, _, _ = hexbox([1.0, 1.0, 1.0], [2, 2, 2])

    @testset "Vector Float64 data" begin
        # Single element
        DV = collect(Float64, 1:length(V1)) # Vertex data (here node number)
        DF = vertex2simplexdata(F1, DV)
        @test isapprox(DF, [mean(DV)], atol=eps_level)

        # Quads
        DV = collect(Float64, 1:length(Vq)) # Vertex data (here node number)
        DF = vertex2simplexdata(Fq, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [12.75, 14.75, 14.75, 14.75, 16.0, 12.75]
        @test isapprox(DF[ind], D_true, atol=eps_level)

        # Triangles
        DV = collect(Float64, 1:length(Vt)) # Vertex data (here node number)
        DF = vertex2simplexdata(Ft, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [8.0, 8.333333333333334, 5.666666666666667, 4.333333333333333, 7.333333333333333, 6.666666666666667]
        @test isapprox(DF[ind], D_true, atol=eps_level)

        # Hexahedral elements
        DV = collect(Float64, 1:length(Vh)) # Vertex data (here node number)
        DF = vertex2simplexdata(Eh, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [7.5, 8.5, 11.5, 16.5, 19.5, 20.5]
        @test isapprox(DF[ind], D_true, atol=eps_level)
    end

    @testset "Vector of Vector Float64 data" begin
        # Single element
        DV = [i*[1.0, 2.0, π] for i in eachindex(V1)] # Vector data for each vertex
        DF = vertex2simplexdata(F1, DV)
        @test isapprox(DF, [mean(DV)], atol=eps_level)

        # Quads
        DV = [i .* [1.0, 2.0, π] for i in eachindex(Vq)] # Vector data for each vertex
        DF = vertex2simplexdata(Fq, DV)

        @testset "simplexcenter" begin
            eps_level = 1e-4
            F, V = geosphere(2, 1.0)
            VC = simplexcenter(F, V)

            @test VC isa typeof(V)
            @test length(VC) == length(F)
            @test isapprox(VC[1:30:end], Point3{Float64}[[-0.3504874080794224, 0.0, -0.9175879469807824], [0.9252211181650858, 0.17425248968910703, -0.2898716471939399], [-0.17425248968910703, -0.2898716471939399, -0.9252211181650858], [0.870241439674047, 0.4295322227262335, -0.15715894749713352], [-0.0876218520198556, 0.14524212567637496, -0.9709982913596904], [0.9709982913596904, 0.0876218520198556, 0.14524212567637496], [-0.5759258522984322, -0.1565463433383235, -0.7844827600958122], [0.7844827600958122, 0.5759258522984322, -0.1565463433383235], [-0.4295322227262335, -0.15715894749713352, -0.870241439674047], [0.8917525488507145, 0.08663063766925146, -0.41096206852816675], [-0.08663063766925146, -0.41096206852816675, -0.8917525488507145]], atol=eps_level)
        end
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [[12.75, 25.5, 40.05530633326987], [14.75, 29.5, 46.33849164044945], [14.75, 29.5, 46.33849164044945], [14.75, 29.5, 46.33849164044945], [16.0, 32.0, 50.26548245743669], [12.75, 25.5, 40.05530633326986]]
        @test isapprox(DF[ind], D_true, atol=eps_level)

        # Triangles
        DV = [i .* [1.0, 2.0, π] for i in eachindex(Vt)] # Vector data for each vertex
        DF = vertex2simplexdata(Ft, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [[8.0, 16.0, 25.132741228718345], [8.333333333333334, 16.666666666666668, 26.179938779914945], [5.666666666666667, 11.333333333333334, 17.802358370342162], [4.333333333333333, 8.666666666666666, 13.613568165555769], [7.333333333333333, 14.666666666666666, 23.03834612632515], [6.666666666666667, 13.333333333333334, 20.943951023931955]]
        @test isapprox(DF[ind], D_true, atol=eps_level)

        # Hexahedral elements
        DV = [i .* [1.0, 2.0, π] for i in eachindex(Vh)] # Vector data for each face
        DF = vertex2simplexdata(Ft, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [[8.0, 16.0, 25.132741228718345], [8.333333333333334, 16.666666666666668, 26.179938779914945], [5.666666666666667, 11.333333333333334, 17.802358370342162], [4.333333333333333, 8.666666666666666, 13.613568165555769], [7.333333333333333, 14.666666666666666, 23.03834612632515], [6.666666666666667, 13.333333333333334, 20.943951023931955]]
        @test isapprox(DF[ind], D_true, atol=eps_level)
    end

    @testset "Vector of Matrix Float64 data" begin

        # Single element
        DV = [i*[1.0 2.0 3.0; 4.0 5.0 6.0] for i in eachindex(V1)] # Matrix data for each vertex
        DF = vertex2simplexdata(F1, DV)
        @test isapprox(DF, [mean(DV)], atol=eps_level)

        # Quads
        DV = [i .* [1.0 2.0 3.0; 4.0 5.0 6.0] for i in eachindex(Vq)] # Matrix data for each vertex
        DF = vertex2simplexdata(Fq, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [[12.75 25.5 38.25; 51.0 63.75 76.5], [14.75 29.5 44.25; 59.0 73.75 88.5], [14.75 29.5 44.25; 59.0 73.75 88.5], [14.75 29.5 44.25; 59.0 73.75 88.5], [16.0 32.0 48.0; 64.0 80.0 96.0], [12.75 25.5 38.25; 51.0 63.75 76.5]]
        @test isapprox(DF[ind], D_true, atol=eps_level)

        # Triangles
        DV = [i .* [1.0 2.0 3.0; 4.0 5.0 6.0] for i in eachindex(Vt)] # Matrix data for each vertex
        DF = vertex2simplexdata(Ft, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [[8.0 16.0 24.0; 32.0 40.0 48.0], [8.333333333333334 16.666666666666668 25.0; 33.333333333333336 41.666666666666664 50.0], [5.666666666666667 11.333333333333334 17.0; 22.666666666666668 28.333333333333332 34.0], [4.333333333333333 8.666666666666666 13.0; 17.333333333333332 21.666666666666668 26.0], [7.333333333333333 14.666666666666666 22.0; 29.333333333333332 36.666666666666664 44.0], [6.666666666666667 13.333333333333334 20.0; 26.666666666666668 33.333333333333336 40.0]]
        @test isapprox(DF[ind], D_true, atol=eps_level)

        # Hexahedral elements
        DV = [i .* [1.0 2.0 3.0; 4.0 5.0 6.0] for i in eachindex(Vh)] # Matrix data for each face
        DF = vertex2simplexdata(Eh, DV)
        ind = round.(Int, range(1, length(DF), 6))
        D_true = [[7.5 15.0 22.5; 30.0 37.5 45.0], [8.5 17.0 25.5; 34.0 42.5 51.0], [11.5 23.0 34.5; 46.0 57.5 69.0], [16.5 33.0 49.5; 66.0 82.5 99.0], [19.5 39.0 58.5; 78.0 97.5 117.0], [20.5 41.0 61.5; 82.0 102.5 123.0]]
        @test isapprox(DF[ind], D_true, atol=eps_level)

    end
end

@testset "simplexcenter" verbose = true begin
    eps_level = 1e-4

    @testset "Triangles" begin
        F, V = geosphere(2, 1.0)
        VC = simplexcenter(F, V)
        ind = round.(Int, range(1, length(VC), 5))

        @test VC isa typeof(V)
        @test length(VC) == length(F)
        VC_true = Point{3,Float64}[[-0.3504874080794224, 0.0, -0.9175879469807824], [-0.4295322227262335, 0.15715894749713352, -0.870241439674047], [-0.7866254783422401, 0.3950724390612581, -0.4435636037400384], [-0.6300791350039167, 0.29832147806366355, -0.6968609080759566], [-0.805121911181463, 0.14017131621592582, -0.5511333847440926]]
        @test isapprox(VC[ind], VC_true, atol=eps_level)
    end

    @testset "Quadrilaterals" begin
        F, V = subquadsphere(2, 1.0)
        VC = simplexcenter(F, V)
        ind = round.(Int, range(1, length(VC), 5))
        @test VC isa typeof(V)
        @test length(VC) == length(F)
        VC_true = Point{3,Float64}[[-0.4880862135232343, -0.48808621352323434, -0.6899970245250848], [-0.5315713537976239, -0.17776434703183086, -0.7868413826784946], [-0.9244699175360369, -0.18881035930699008, -0.18881035930699008], [-0.7868413826784945, -0.17776434703183086, -0.5315713537976239], [-0.6899970245250847, -0.4880862135232342, -0.4880862135232342]]
        @test isapprox(VC[ind], VC_true, atol=eps_level)
    end
end

@testset "normalizevector" verbose = true begin
    eps_level = 1e-4

    @testset "Single vector" begin
        v = Vec{3,Float64}(0.0, 0.0, pi)
        n = normalizevector(v)
        @test n isa typeof(v)
        @test n == [0.0, 0.0, 1.0]

        v = Vec{3,Float64}(1.0, 1.0, 0.0)
        n = normalizevector(v)
        @test n isa typeof(v)
        @test isapprox(n, √2/2*[1.0, 1.0, 0.0], atol=eps_level)

        v = Point{3,Float64}(1.0, 1.0, 1.0)
        n = normalizevector(v)
        @test n isa typeof(v)
        @test isapprox(n, √3/3*[1.0, 1.0, 1.0], atol=eps_level)
    end

    @testset "Vector set" begin
        F, V = cube(1.0)
        N = facenormal(F, V)
        U = [Vec{3,Float64}(n ./ (1.0 .+ rand(1))) for n in N]
        NN = normalizevector(U)

        @test eltype(NN) == eltype(U)
        @test isapprox(NN, N, atol=eps_level)
    end
end

@testset "circlepoints" verbose = true begin
    eps_level = 1e-4

    @testset "with value" begin
        r = 2.0
        n = 40
        V = circlepoints(r, n; dir=:acw)
        ind = round.(Int, range(1, length(V), 5))
        d = [sqrt(sum(v .^ 2)) for v in V]
        @test V isa Vector{Point3{Float64}}
        @test length(V) == n
        @test isapprox(d, fill(r, n), atol=eps_level)
        @test isapprox(V[ind], Point3{Float64}[[2.0, 0.0, 0.0],
            [1.2246467991473532e-16, 2.0, 0.0], [-1.9753766811902753, 0.31286893008046196, 0.0],
            [-0.31286893008046207, -1.9753766811902753, 0.0],
            [1.9753766811902753, -0.31286893008046224, 0.0]], atol=eps_level)

        V = circlepoints(r, n; dir=:cw)
        ind = round.(Int, range(1, length(V), 5))
        d = [sqrt(sum(v .^ 2)) for v in V]
        @test V isa Vector{Point3{Float64}}
        @test length(V) == n
        @test isapprox(d, fill(r, n), atol=eps_level)
        @test isapprox(V[ind], Point3{Float64}[[2.0, 0.0, 0.0], [1.2246467991473532e-16, -2.0, 0.0],
            [-1.9753766811902753, -0.31286893008046196, 0.0], [-0.31286893008046207, 1.9753766811902753, 0.0],
            [1.9753766811902753, 0.31286893008046224, 0.0]], atol=eps_level)

        V = circlepoints(Float32, r,n; dir=:acw)
        @test eltype(V) == Point{3, Float32}
    end

    @testset "with tuple (ellipse)" begin
        n = 44
        r = (2.0, 3.0)
        V = circlepoints(r, n; dir=:cw)
        xMax = maximum([v[1] for v in V])
        yMax = maximum([v[2] for v in V])
        ind = round.(Int, range(1, length(V), 5))
        @test V isa Vector{Point3{Float64}}
        @test length(V) == n
        @test isapprox(xMax, r[1], atol=eps_level)
        @test isapprox(yMax, r[2], atol=eps_level)
    end

    @testset "with function" begin
        r = 1.0
        n = 40
        rFun(t) = r + 0.5 .* sin(3 * t)
        V = circlepoints(rFun, n)
        ind = round.(Int, range(1, length(V), 5))

        @test V isa Vector{Point3{Float64}}
        @test length(V) == n
        @test isapprox(V[ind], Point3{Float64}[[1.0, 0.0, 0.0], [3.061616997868383e-17, 0.5, 0.0],
            [-1.2118889022619925, 0.1919443455202825, 0.0], [-0.22612652951961248, -1.4277067182626626, 0.0],
            [0.7634877789282826, -0.12092458456017953, 0.0]], atol=eps_level)

        V = circlepoints(rFun, n; dir=:cw)
        ind = round.(Int, range(1, length(V), 5))

        @test V isa Vector{Point3{Float64}}
        @test length(V) == n
        @test isapprox(V[ind], Point3{Float64}[[1.0, 0.0, 0.0], [9.184850993605148e-17, -1.5, 0.0],
            [-0.7634877789282828, -0.12092458456017946, 0.0], [-0.08674240056084957, 0.5476699629276127, 0.0],
            [1.2118889022619928, 0.19194434552028272, 0.0]], atol=eps_level)
    end

end

@testset "loftlinear" verbose = true begin
    eps_level = 1e-4

    r = 1.0
    nc = 5
    n = Vec{3,Float64}(pi, pi, pi) # Offset vector
    nSmall = Vec{3,Float64}(0.0, 0.0, 0.01*((2*pi*r)/nc)) # Offset vector
    V1 = circlepoints(r, nc; dir=:cw)
    V2 = [v .+ n for v in V1]
    V2_close = [v .+ nSmall for v in V1]
    num_steps = 3

    @testset "Errors" begin
        @test_throws ArgumentError loftlinear(V1, V2; num_steps=num_steps, close_loop=true, face_type=:wrong)
        @test_throws ArgumentError loftlinear(V1, V2[1:end-1]; num_steps=num_steps, close_loop=true)
        @test_throws ArgumentError loftlinear(V1, V2; num_steps=1, close_loop=true)
    end

    @testset "quad" begin
        F, V = loftlinear(V1, V2; num_steps=num_steps, close_loop=true, face_type=:quad)
        ind = round.(Int, range(1, length(V), 5))

        @test F isa Vector{QuadFace{Int}}
        @test length(F) == nc*(num_steps-1)
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point3{Float64}[[1.0, 0.0, 0.0], [-0.8090169943749475, 0.587785252292473, 0.0], [0.7617793324199491, 0.9830110745024232, 1.5707963267948966], [3.4506096479647406, 2.1905361372946395, 3.141592653589793], [3.4506096479647406, 4.092649169884947, 3.141592653589793]], atol=eps_level)

        # Providing "nothing" for the number of steps should create point spacing based number of steps
        F, V = loftlinear(V1, V2; num_steps=nothing, close_loop=true, face_type=:quad)
        @test length(V)/nc == 1+ceil(Int, norm(n)/(0.5*(pointspacingmean(V1)+pointspacingmean(V2))))

        # Providing "nothing" for the number of steps and having a small depth should result in num_steps defaulting to 2
        F, V = loftlinear(V1, V2_close; num_steps=nothing, close_loop=true, face_type=:quad)
        @test length(V) == length(V1)*2
    end

    @testset "tri" begin
        F, V = loftlinear(V1, V2; num_steps=num_steps, close_loop=true, face_type=:tri)
        ind = round.(Int, range(1, length(V), 5))

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc*(num_steps-1))*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [-0.8090169943749475, 0.587785252292473, 0.0], [0.5802030396500877, 1.5707963267948963, 1.5707963267948966], [3.4506096479647406, 2.1905361372946395, 3.141592653589793], [3.4506096479647406, 4.092649169884947, 3.141592653589793]], atol=eps_level)
    end

    @testset "forwardslash" begin
        F, V = loftlinear(V1, V2; num_steps=num_steps, close_loop=true, face_type=:forwardslash)
        ind = round.(Int, range(1, length(V), 5))

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc*(num_steps-1))*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point3{Float64}[[1.0, 0.0, 0.0], [-0.8090169943749475, 0.587785252292473, 0.0], [0.7617793324199491, 0.9830110745024232, 1.5707963267948966], [3.4506096479647406, 2.1905361372946395, 3.141592653589793], [3.4506096479647406, 4.092649169884947, 3.141592653589793]], atol=eps_level)
    end

    @testset "quad2tri" begin
        F, V = loftlinear(V1, V2; num_steps=num_steps, close_loop=true, face_type=:quad2tri)
        ind = round.(Int, range(1, length(V), 5))

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc*(num_steps-1))*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point3{Float64}[[1.0, 0.0, 0.0], [-0.8090169943749475, 0.587785252292473, 0.0], [0.7617793324199491, 0.9830110745024232, 1.5707963267948966], [3.4506096479647406, 2.1905361372946395, 3.141592653589793], [3.4506096479647406, 4.092649169884947, 3.141592653589793]], atol=eps_level)
    end
end

@testset "grid2surf" verbose = true begin

    nc = 11
    t = range(0, 2.0*π-(2.0*π)/nc, nc)
    V1 = [Point3{Float64}(cos(tt), sin(tt), 0.0) for tt in t]
    V2 = [Point3{Float64}(v[1], v[2], v[3]+2.0) for v in V1]
    V3 = [Point3{Float64}(v[1], v[2], v[3]+4.0) for v in V1]
    V4 = [Point3{Float64}(v[1], v[2], v[3]+6.0) for v in V1]
    Vp2 = vcat(V1, V2)
    Vp3 = vcat(V1, V2, V3)
    Vp4 = vcat(V1, V2, V3, V4)

    @testset "errors" begin
        num_steps=4 # i.e. too many
        @test_throws ArgumentError grid2surf(Vp3, num_steps; periodicity=(false, false), face_type=:quad)
    end

    @testset "gridpoints" begin
        num_steps = 5
        V = gridpoints(range(0.0, 2.0*π, num_steps), range(0.0, 2.0*π, num_steps), 1.0)
        F = grid2surf(V, num_steps; face_type=:quad, periodicity=(false, false))
        @test length(F) == (num_steps-1)^2
    end

    @testset "2 points 2 steps" begin
        # Example curves
        num_steps = 2
        nct = 2
        tc = range(0, 2.0*π-(2.0*π/nct), nct)
        Vc = [Point3{Float64}(cos(tt), sin(tt), 0.0) for tt ∈ tc]
        zLevels = range(0.0, 3.0, num_steps)
        Vp = deepcopy(Vc)
        for i ∈ 2:num_steps
            append!(Vp, deepcopy(Vc) .+ Point3{Float64}(0.0, 0.0, zLevels[i]))
        end

        Vs1 = deepcopy(Vp) # copy since face_type = :tri will modify input vertices
        Fs1 = grid2surf(Vs1, num_steps; face_type=:tri_even, periodicity=(false, false), tri_dir=1)
        @test Fs1 isa Vector{TriangleFace{Int}}
        @test length(Fs1) == (nct-1)*(num_steps-1)*2

        Vs2 = deepcopy(Vp) # copy since face_type = :tri will modify input vertices
        Fs2 = grid2surf(Vs2, num_steps; face_type=:tri_even, periodicity=(false, false), tri_dir=2)
        @test Fs2 isa Vector{TriangleFace{Int}}
        @test length(Fs2) == (nct-1)*(num_steps-1)*2
    end

    @testset "quad" begin
        #Non-closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(false, false), face_type=:quad)
        @test F isa Vector{QuadFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)

        # Closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(true, false), face_type=:quad)
        @test F isa Vector{QuadFace{Int}}
        @test length(F) == nc*(num_steps-1)

        # 3 layers
        num_steps = 3
        F = grid2surf(Vp3, num_steps; periodicity=(true, false), face_type=:quad)
        @test F isa Vector{QuadFace{Int}}
        @test length(F) == nc*(num_steps-1)

        # 4 layers
        num_steps = 4
        F = grid2surf(Vp4, num_steps; periodicity=(true, false), face_type=:quad)
        @test F isa Vector{QuadFace{Int}}
        @test length(F) == nc*(num_steps-1)
    end

    @testset "forwardslash" begin
        #Non-closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(false, false), face_type=:forwardslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2

        # Closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(true, false), face_type=:forwardslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 3 layers
        num_steps = 3
        F = grid2surf(Vp3, num_steps; periodicity=(true, false), face_type=:forwardslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 4 layers
        num_steps = 4
        F = grid2surf(Vp4, num_steps; periodicity=(true, false), face_type=:forwardslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2
    end

    @testset "backslash" begin
        #Non-closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(false, false), face_type=:backslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2

        # Closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(true, false), face_type=:backslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 3 layers
        num_steps = 3
        F = grid2surf(Vp3, num_steps; periodicity=(true, false), face_type=:backslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 4 layers
        num_steps = 4
        F = grid2surf(Vp4, num_steps; periodicity=(true, false), face_type=:backslash)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2
    end

    @testset "tri" begin
        #Non-closed loop
        num_steps = 2
        F = grid2surf(deepcopy(Vp2), num_steps; periodicity=(false, false), face_type=:tri)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2

        # Closed loop
        num_steps = 2
        F = grid2surf(deepcopy(Vp2), num_steps; periodicity=(true, false), face_type=:tri)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 3 layers, tri_dir=1
        num_steps = 3
        F = grid2surf(deepcopy(Vp3), num_steps; periodicity=(true, false), face_type=:tri, tri_dir=1)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 3 layers, tri_dir=2
        num_steps = 3
        F = grid2surf(deepcopy(Vp3), num_steps; periodicity=(true, false), face_type=:tri, tri_dir=2)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 4 layers, tri_dir=1
        num_steps = 4
        F = grid2surf(deepcopy(Vp4), num_steps; periodicity=(true, false), face_type=:tri, tri_dir=1)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 4 layers, tri_dir=2
        num_steps = 4
        F = grid2surf(deepcopy(Vp4), num_steps; periodicity=(true, false), face_type=:tri, tri_dir=2)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

    end

    @testset "tri_even" begin
        #Non-closed loop
        num_steps = 2
        F = grid2surf(deepcopy(Vp2), num_steps; periodicity=(false, false), face_type=:tri_even)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2

        # Closed loop
        num_steps = 2
        F = grid2surf(deepcopy(Vp2), num_steps; periodicity=(true, false), face_type=:tri_even)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 3 layers, tri_dir=1
        num_steps = 3
        F = grid2surf(deepcopy(Vp3), num_steps; periodicity=(true, false), face_type=:tri_even, tri_dir=1)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 3 layers, tri_dir=2
        num_steps = 3
        F = grid2surf(deepcopy(Vp3), num_steps; periodicity=(true, false), face_type=:tri_even, tri_dir=2)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 4 layers, tri_dir=1
        num_steps = 4
        F = grid2surf(deepcopy(Vp4), num_steps; periodicity=(true, false), face_type=:tri_even, tri_dir=1)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 4 layers, tri_dir=2
        num_steps = 4
        F = grid2surf(deepcopy(Vp4), num_steps; periodicity=(true, false), face_type=:tri_even, tri_dir=2)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2
    end

    @testset "quad2tri" begin
        #Non-closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(false, false), face_type=:quad2tri)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2

        # Closed loop
        num_steps = 2
        F = grid2surf(Vp2, num_steps; periodicity=(true, false), face_type=:quad2tri)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2

        # 3 layers
        num_steps = 3
        F = grid2surf(Vp3, num_steps; periodicity=(true, false), face_type=:quad2tri)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2
    end

    @testset "double periodic" begin
        # Example curves
        r = 1.0
        nc = 16
        t = range(2.0*π-(2.0*π/nc), 0, nc)
        Vc = [Point3{Float64}(2.0+cos(tt), 0.0, sin(tt)) for tt ∈ t]
        n = Vec{3,Float64}(0.0, 0.0, 1.0)
        num_steps = 25

        # Create test data consisting of a revolved circle (resulting in a doughnut shape) 
        _, V = revolvecurve(Vc; extent=(2*pi-(2*pi/num_steps)), direction=:negative, n=n, num_steps=num_steps, periodicity=(false, false), face_type=:quad)

        Vn1 = deepcopy(V)
        F = grid2surf(Vn1, num_steps; face_type=:tri_even, periodicity=(true, true), tri_dir=1)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*num_steps*2

        Vn2 = deepcopy(V)
        F = grid2surf(Vn2, num_steps; face_type=:tri_even, periodicity=(true, true), tri_dir=2)
        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*num_steps*2

    end
end

@testset "dirplot" verbose = true begin
    F, V = cube(1.0)
    U = vertexnormal(F, V)

    fig = Figure(size=(800, 800))
    ax = Axis3(fig[1, 1], aspect=:data, xlabel="X", ylabel="Y", zlabel="Z", title="Direction data plot")
    hp = poly!(ax, GeometryBasics.Mesh(V, F), strokewidth=3, color=:white, shading=FastShading)
    hp1 = dirplot(ax, V, U; color=:black, linewidth=3, scaleval=1.0, style=:from)
    hp2 = dirplot(ax, V, U; color=:black, linewidth=3, scaleval=1.0, style=:to)
    hp3 = dirplot(ax, V, U; color=:black, linewidth=3, scaleval=1.0, style=:through)

    Mp = hp1[1][]

    @testset "Errors" begin
        @test_throws ArgumentError dirplot(ax, V, U; color=:black, linewidth=3, scaleval=1.0, style=:wrong)
    end

    @testset "Styles" begin
        @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test typeof(hp2) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test typeof(hp3) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test length(faces(Mp)) == length(V)
    end

    @testset "Single point and vector" begin
        P = Point{3,Float64}(0.0, 0.0, 0.0)
        N = Point{3,Float64}(0.0, 0.0, 1.0)

        Pv = Point{3,Float64}(0.0, 0.0, 0.0)
        Nv = Vec{3,Float64}(0.0, 0.0, 1.0)

        @test_throws ArgumentError dirplot(ax, Pv, Nv; color=:blue, linewidth=3, scaleval=1.0, style=:wrong)
        hp1 = dirplot(ax, P, N; color=:blue, linewidth=3, scaleval=1.0, style=:from)
        hp2 = dirplot(ax, P, N; color=:blue, linewidth=3, scaleval=1.0, style=:to)
        hp3 = dirplot(ax, P, N; color=:blue, linewidth=3, scaleval=1.0, style=:through)

        @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test typeof(hp2) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test typeof(hp3) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test_throws ArgumentError dirplot(ax, P, N; color=:blue, linewidth=3, scaleval=1.0, style=:wrong)
    end
end

@testset "normalplot" verbose = true begin
    F, V = cube(1.0)

    fig = Figure(size=(800, 800))
    ax = Axis3(fig[1, 1], aspect=:data, xlabel="X", ylabel="Y", zlabel="Z", title="Direction data plot")
    hp = poly!(ax, GeometryBasics.Mesh(V, F), strokewidth=3, color=:white, shading=FastShading)

    @testset "Errors" begin
        @test_throws ArgumentError normalplot(ax, GeometryBasics.Mesh(V, F); type_flag=:wrong, color=:black, linewidth=3, scaleval=nothing)
    end

    @testset "type_flag options" begin
        hp1 = normalplot(ax, F, V; type_flag=:face, color=:black, linewidth=3, scaleval=nothing)
        Mp = hp1[1][]
        @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test length(faces(Mp)) == length(F)

        hp1 = normalplot(ax, F, V; type_flag=:vertex, color=:black, linewidth=3, scaleval=nothing)
        Mp = hp1[1][]
        @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test length(faces(Mp)) == length(V)

        hp1 = normalplot(ax, F, V; type_flag=:vertex, color=:black, linewidth=3, scaleval=nothing)
        Mp = hp1[1][]
        @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test length(faces(Mp)) == length(V)

        fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_control_mesh.obj")
        Mn = load(fileName_mesh)
        F = tofaces(faces(Mn))
        V = [Point{3,Float64}(v) for v in coordinates(Mn)]

        hp1 = normalplot(ax, F, V; type_flag=:vertex, color=:black, linewidth=3, scaleval=nothing)
        Mp = hp1[1][]
        @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
        @test length(faces(Mp)) == length(V)

        hp1 = normalplot(ax, Mn; type_flag=:face)
        Mp = hp1[1][]
        @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float32,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float32}}},Vector{LineFace{Int64}}}}}
        @test length(faces(Mp)) == length(F)
    end
end

@testset "edgeangles" begin
    eps_level = 1e-4
    # Regular cube
    F, V = cube(1.0)

    # Build deformation gradient tensor to induce shear with known angles
    fDef = zeros(3, 3)
    for i=1:3
        fDef[i, i]=1.0
    end
    a = pi/4 # "45 degree shear"  
    fDef[1, 2] = tan(a)

    # Sheared cube coordinates
    V2 = [eltype(V)(fDef*v) for v in V]

    A = edgeangles(F, V) # Angles for regular cube
    A2 = edgeangles(F, V2) # Angles for sheared cube
    @test all([all(a .== pi/2) for a in A]) # All right angles in undeformed cube
    @test isapprox(sort(unique(reduce(vcat, A2))), [pi/4, pi/2, pi/2+pi/4], atol=eps_level)

    A = edgeangles(F, V; deg=true) # Angles for regular cube
    A2 = edgeangles(F, V2; deg=true)
    @test all([all(a .== 90) for a in A]) # All right angles in undeformed cube
    @test isapprox(sort(unique(reduce(vcat, A2))), [45.0, 90.0, 135.0], atol=eps_level)

    # Single face test
    a = edgeangles(F[1], V; deg=true) # Angles for regular cube
    a2 = edgeangles(F[1], V2; deg=true)
    @test all([all(a .== 90) for a in a]) # All right angles in undeformed cube
    @test isapprox(sort(unique(vcat, a2)), [45.0, 135.0], atol=eps_level)
end

@testset "quad2tri" begin
    F, V = cube(1.0)

    # Build deformation gradient tensor to induce shear with known angles
    f = zeros(3, 3)
    for i=1:3
        f[i, i]=1.0
    end
    a = pi/6 # "45 degree shear"  
    f[1, 2] = tan(a)
    V = topoints([f*v for v in V]) # Shear the cube

    # Build deformation gradient tensor to induce shear with known angles
    f = zeros(3, 3)
    for i=1:3
        f[i, i]=1.0
    end
    a = pi/6 # "45 degree shear"  
    f[3, 1] = tan(a)
    V = topoints([f*v for v in V]) # Shear the cube

    @testset "Errors" begin
        @test_throws ArgumentError quad2tri(F, V; convert_method=:wrong)
    end

    @testset "convert_method variations" begin
        Ft = quad2tri(F, V; convert_method=:forward)
        @test Ft == TriangleFace{Int64}[TriangleFace{Int64}(1, 2, 3), TriangleFace{Int64}(3, 4, 1), TriangleFace{Int64}(8, 7, 6), TriangleFace{Int64}(6, 5, 8), TriangleFace{Int64}(8, 5, 1), TriangleFace{Int64}(1, 4, 8), TriangleFace{Int64}(6, 7, 3), TriangleFace{Int64}(3, 2, 6), TriangleFace{Int64}(7, 8, 4), TriangleFace{Int64}(4, 3, 7), TriangleFace{Int64}(5, 6, 2), TriangleFace{Int64}(2, 1, 5)]

        Ft = quad2tri(F, V; convert_method=:backward)
        @test Ft == TriangleFace{Int64}[TriangleFace{Int64}(1, 2, 4), TriangleFace{Int64}(2, 3, 4), TriangleFace{Int64}(8, 7, 5), TriangleFace{Int64}(7, 6, 5), TriangleFace{Int64}(8, 5, 4), TriangleFace{Int64}(5, 1, 4), TriangleFace{Int64}(6, 7, 2), TriangleFace{Int64}(7, 3, 2), TriangleFace{Int64}(7, 8, 3), TriangleFace{Int64}(8, 4, 3), TriangleFace{Int64}(5, 6, 1), TriangleFace{Int64}(6, 2, 1)]

        Ft = quad2tri(F, V; convert_method=:angle)
        @test Ft == TriangleFace{Int64}[TriangleFace{Int64}(1, 2, 4), TriangleFace{Int64}(2, 3, 4), TriangleFace{Int64}(8, 7, 6), TriangleFace{Int64}(6, 5, 8), TriangleFace{Int64}(8, 5, 4), TriangleFace{Int64}(5, 1, 4), TriangleFace{Int64}(6, 7, 3), TriangleFace{Int64}(3, 2, 6), TriangleFace{Int64}(7, 8, 3), TriangleFace{Int64}(8, 4, 3), TriangleFace{Int64}(5, 6, 2), TriangleFace{Int64}(2, 1, 5)]
    end
end

@testset "remove_unused_vertices" begin
    F, V = geosphere(2, 1.0)
    VC = simplexcenter(F, V)
    F = [F[i] for i in findall(map(v -> v[3] > 0, VC))] # Remove some faces
    Fn, Vn, indFix = remove_unused_vertices(F, V)

    @test Fn isa Vector{TriangleFace{Int}}
    @test Vn isa Vector{Point3{Float64}}
    @test length(F) == length(Fn)
    @test length(Vn) == maximum(reduce(vcat, Fn))

    F, V = geosphere(2, 1.0)
    f = F[1]
    fn, Vn, indFix = remove_unused_vertices(f, V)
    @test length(Vn) == length(f)

    # Check empty results
    Fn, Vn, indFix = remove_unused_vertices(Vector{TriangleFace{Int}}(), V)
    @test isempty(Fn)
    @test isempty(Vn)
end

@testset "remove_unused_vertices!" begin
    F, V = geosphere(2, 1.0)
    VC = simplexcenter(F, V)
    F = [F[i] for i in findall(map(v -> v[3] > 0, VC))] # Remove some faces
    Fn = deepcopy(F)
    Vn = deepcopy(V)
    indFix = remove_unused_vertices!(Fn, Vn)

    @test Fn isa Vector{TriangleFace{Int}}
    @test Vn isa Vector{Point3{Float64}}
    @test length(F) == length(Fn)
    @test length(Vn) == maximum(reduce(vcat, Fn))

    # Check empty results
    _, V = geosphere(2, 1.0)
    indFix = remove_unused_vertices!(Vector{TriangleFace{Int}}(), V)
    @test isempty(V)
    @test isempty(indFix)
end

@testset "trisurfslice" begin
    eps_level = 1e-2

    r = 2.5 # Sphere radius
    F, V = geosphere(3, r)
    A = sum(facearea(F, V))
    p = Point{3,Float32}(0, 0, 0) # Float32 so conversion is tested

    function checkRad(En, Vn, rTrue, eps_level)
        ind_En = unique(reduce(vcat, En))
        d = [norm(v) for v in Vn[ind_En]]
        return isapprox((mean(d)-rTrue) .^ 2, 0.0, atol=eps_level)
    end

    @testset "Slicing sphere, test radius of cut" begin
        snapTolerance = 1e-6
        N = [Vec{3,Float32}(1.0, 0.0, 0.0),
            Vec{3,Float32}(0.0, 1.0, 0.0),
            Vec{3,Float32}(0.0, 0.0, 1.0)] # Float32 so conversion is tested
        for output_type = [:full, :above, :below]
            for n in N # For each cutting plane normal                
                Fn, Vn, Cn, En = trisurfslice(F, V, n, p; output_type=output_type, snapTolerance=snapTolerance)
                An = sum(facearea(Fn, Vn))                
                if output_type == :full
                    @test isapprox(An, A, atol=eps_level)
                else
                    @test isapprox(An, A/2.0, atol=eps_level)
                end
                @test checkRad(En, Vn, r, eps_level) # Check if cut defines a circle of expected radius
            end
        end
    end

    # Check Errors
    @testset "Errors" begin
        n = Vec{3,Float64}(0, 0, 1)
        @test_throws ArgumentError trisurfslice(F, V, n, p; output_type=:wrong)
    end
end

@testset "count_edge_face" verbose = true begin
    @testset "Single triangle" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        E = meshedges(F)
        Eu, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        count_E2F = count_edge_face(F, Eu, indReverse)
        @test count_E2F == [1, 1, 1]

        # Reduced input set 
        count_E2F = count_edge_face(F)
        @test count_E2F == [1, 1, 1]

    end

    @testset "Single quad" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        E = meshedges(F)
        Eu, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        count_E2F = count_edge_face(F, Eu, indReverse)
        @test count_E2F == [1, 1, 1, 1]
    end

    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 4, 3)]
        E = meshedges(F)
        Eu, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        count_E2F = count_edge_face(F, Eu, indReverse)
        @test count_E2F == [1, 1, 1, 1, 2]
    end

    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(6, 5, 4, 3)]
        E = meshedges(F)
        Eu, _, indReverse = gunique(E; return_unique=Val(true), return_index=Val(true), return_inverse=Val(true), sort_entries=true)
        count_E2F = count_edge_face(F, Eu, indReverse)
        @test count_E2F == [1, 1, 1, 1, 2, 1, 1]
    end

end

@testset "boundaryedges" verbose = true begin

    @testset "Set of edges" begin
        E = LineFace{Int}[[1, 2], [2, 1], [3, 1], [4, 2], [2, 4]]
        Eb = boundaryedges(E)
        @test Eb == LineFace{Int}[[3, 1]]
    end

    @testset "Single triangle" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        Eb = boundaryedges(F)
        @test Eb == LineFace{Int}[[1, 2], [2, 3], [3, 1]]
    end

    @testset "Single quad" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        Eb = boundaryedges(F)
        @test Eb == LineFace{Int}[[1, 2], [2, 3], [3, 4], [4, 1]]
    end

    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 4, 3)]
        Eb = boundaryedges(F)
        @test Eb == LineFace{Int}[[1, 2], [1, 4], [2, 3], [4, 3]]
    end

    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(6, 5, 4, 3)]
        Eb = boundaryedges(F)
        @test Eb == LineFace{Int}[[1, 2], [6, 5], [2, 3], [5, 4], [4, 1], [3, 6]]
    end

end

@testset "boundaryfaces" verbose = true begin
    @testset "Tetrahedron (all boundary faces)" begin
        F, _ = platonicsolid(1)
        Fb = boundaryfaces(F)
        @test F == Fb
        @test typeof(F) == typeof(Fb)
    end

    @testset "Sphere mesh (all boundary faces)" begin
        F, _ = geosphere(2, 1.0)
        Fb = boundaryfaces(F)
        @test F == Fb
        @test typeof(F) == typeof(Fb)
    end

    @testset "Tetrahedral mesh of a sphere" begin
        F1, V1 = geosphere(3, 1.0)
        E, V, CE, Fb, Cb = tetgenmesh(F1, V1)
        F = element2faces(E)

        Fb1 = boundaryfaces(F)
        @test length(Fb1) == length(F1)
        @test typeof(Fb1) == typeof(F1)

        Fb2 = boundaryfaces(E)
        @test length(Fb2) == length(F1)
        @test typeof(Fb2) == typeof(F1)
        @test Fb1 == Fb2
    end

    @testset "Hex. mesh of a cube" begin
        sampleSize = 10.0
        pointSpacing = 2.0
        boxDim = sampleSize .* [1.0, 1.0, 1.0] # Dimensionsions for the box in each direction
        boxEl = ceil.(Int, boxDim ./ pointSpacing) # Number of elements to use in each direction 
        E, V, F, Fbq, CFb_type = hexbox(boxDim, boxEl)
        F = element2faces(E)

        Fb1 = boundaryfaces(F)
        @test length(Fb1) == length(Fbq)
        @test typeof(Fb1) == typeof(F)

        Fb2 = boundaryfaces(E)
        @test length(Fb2) == length(Fbq)
        @test typeof(Fb2) == typeof(F)
        @test Fb1 == Fb2
    end

    @testset "Hex. mesh with element labels" begin
        sampleSize = 10
        pointSpacing = 2.0
        boxDim = sampleSize .* [1.0, 1.0, 1.0] # Dimensionsions for the box in each direction
        boxEl = ceil.(Int, boxDim ./ pointSpacing) # Number of elements to use in each direction 
        E, V, F, Fb, CFb_type = hexbox(boxDim, boxEl)
        VE = simplexcenter(E, V)
        elementLabels = [v[3]<=eps(0.0) for v in VE]

        # Get boundary faces from either the total set of element faces or the elements    
        Fb_normal = boundaryfaces(E)
        Fb = boundaryfaces(E; elementLabels=elementLabels)

        # Check for added boundary faces between label layer *will be boxEl[1]*boxEl[2]
        @test length(Fb) == length(Fb_normal) + boxEl[1]*boxEl[2]
    end

end

@testset "boundaryfaceindices" verbose = true begin
    @testset "Tetrahedron (all boundary faces)" begin
        F, _ = platonicsolid(1)
        indB = boundaryfaceindices(F)
        @test sort(indB) == collect(1:length(F))
        @test typeof(indB) == Vector{Int}
    end

    @testset "Sphere mesh (all boundary faces)" begin
        F, _ = geosphere(2, 1.0)
        indB = boundaryfaceindices(F)
        @test sort(indB) == collect(1:length(F))
        @test typeof(indB) == Vector{Int}
    end

    @testset "Tetrahedral mesh of a sphere" begin
        F1, V1 = geosphere(3, 1.0)
        E, V, CE, Fb, Cb = tetgenmesh(F1, V1)
        F = element2faces(E)

        Fb1 = boundaryfaces(F)
        indB = boundaryfaceindices(F)
        @test F[indB] == Fb1
    end

    @testset "Hex. mesh of a cube" begin
        sampleSize = 10
        pointSpacing = 2
        boxDim = sampleSize .* [1, 1, 1] # Dimensionsions for the box in each direction
        boxEl = ceil.(Int, boxDim ./ pointSpacing) # Number of elements to use in each direction 
        E, V, F, Fbq, CFb_type = hexbox(boxDim, boxEl)
        F = element2faces(E)

        Fb1 = boundaryfaces(F)
        indB = boundaryfaceindices(F)
        @test F[indB] == Fb1
    end

    @testset "Hex. mesh with element labels" begin
        # Create two layers (in z-dir.) of labelled elements
        sampleSize = 10.0
        pointSpacing = 2.0
        boxDim = sampleSize .* [1.0, 1.0, 1.0] # Dimensionsions for the box in each direction
        boxEl = ceil.(Int, boxDim ./ pointSpacing) # Number of elements to use in each direction 
        E, V, F, Fb, CFb_type = hexbox(boxDim, boxEl)
        VE = simplexcenter(E, V)
        elementLabels = [v[3]<=eps(0.0) for v in VE] # Element labels based on Z-coordinate

        # Get boundary face indices 
        indBoundaryFacesNormal = boundaryfaceindices(F)

        # Get boundary face indices 
        indBoundaryFacesLabel = boundaryfaceindices(F; elementLabels=elementLabels)

        # Check for added boundary faces between label layer *will be boxEl[1]*boxEl[2]
        @test length(indBoundaryFacesLabel) == length(indBoundaryFacesNormal) + boxEl[1]*boxEl[2]

    end
end

@testset "_element_facetype" verbose = true begin
    T = Int
    @test Comodo._element_facetype(Vector{Tet4{T}}(undef, 3)) == TriangleFace{T}
    @test Comodo._element_facetype(Vector{Tet10{T}}(undef, 3)) == NgonFace{6,T}
    @test Comodo._element_facetype(Vector{Tet15{T}}(undef, 3)) == NgonFace{6,T}
    @test Comodo._element_facetype(Vector{Hex8{T}}(undef, 3)) == QuadFace{T}
    @test Comodo._element_facetype(Vector{Hex20{T}}(undef, 3)) == NgonFace{8,T}
    @test Comodo._element_facetype(Vector{Hex27{T}}(undef, 3)) == NgonFace{8,T}
    @test Comodo._element_facetype(Vector{Penta6{T}}(undef, 3)) == (TriangleFace{T}, QuadFace{T})
    @test Comodo._element_facetype(Vector{Penta15{T}}(undef, 3)) == (NgonFace{6,T}, NgonFace{8,T})
end

@testset "edges2curve" verbose = true begin

    # Empty input
    E = LineFace{Int}[]
    ind = edges2curve(E)
    @test isempty(ind)

    # Open curve
    E = LineFace{Int}[[1, 2], [2, 3], [3, 4], [4, 5]]
    ind = edges2curve(E)
    @test ind == [1, 2, 3, 4, 5]

    # Closed curve
    E = LineFace{Int}[[1, 2], [2, 3], [3, 1]]
    ind = edges2curve(E)
    @test ind == [1, 2, 3, 1]

    # Closed curve, remove last
    E = LineFace{Int}[[1, 2], [2, 3], [3, 1]]
    ind = edges2curve(E; remove_last=true)
    @test ind == [1, 2, 3]

    # Disconnected edges
    E = LineFace{Int}[[1, 2], [2, 3], [3, 4], [4, 5], [7, 8]]
    @test_throws Exception edges2curve(E)

    # Invalid curve with branch
    E = LineFace{Int}[[1, 2], [2, 3], [3, 4], [4, 5], [5, 3]]
    @test_throws Exception edges2curve(E)

    # Closed curve with two branches (two apparent start points)
    E = LineFace{Int}[[6, 1], [1, 2], [2, 3], [3, 4], [4, 1], [4, 5]]
    @test_throws Exception edges2curve(E)

    # Back tracking
    E = LineFace{Int}[[1, 2], [2, 3], [3, 4], [4, 5], [5, 3]]
    @test_throws Exception edges2curve(E)

    # Closed curve
    E = LineFace{Int}[[1, 2], [2, 3], [3, 1], [4, 5], [5, 6], [6, 7]]
    @test_throws Exception edges2curve(E)

end

@testset "pointspacingmean" verbose = true begin
    eps_level = 1e-6
    @testset "Curve" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.75, 0.0, 0.0], [1.75, 0.0, 0.0]]
        r = pointspacingmean(V)
        @test isapprox(r, mean(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Single edge" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0]]
        e = LineFace{Int}([1, 2])
        r = pointspacingmean(e, V)
        @test isapprox(r, mean(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Edges" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.75, 0.0, 0.0], [1.75, 0.0, 0.0]]
        E = LineFace{Int}[[1, 2], [2, 3], [3, 4]]
        r = pointspacingmean(E, V)
        @test isapprox(r, mean(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Single face" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.25, 0.5, 0.0], [0, 0.5, 0.0], [0.0, 0.0, 0.0]]
        f = QuadFace{Int}(1, 2, 3, 4)
        r = pointspacingmean(f, V)
        @test isapprox(r, mean(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Faces" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.25, 0.5, 0.0], [0, 0.5, 0.0], [0.0, 0.0, 0.0]]
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(1, 2, 3, 4)]
        r = pointspacingmean(F, V)
        @test isapprox(r, mean(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Mixed mesh" begin
        F1, V1 = cube(sqrt(3)/2)
        F2, V2 = tetrahedron(sqrt(3)/2)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        r = pointspacingmean(F, V)
        @test isapprox(r, 1.1380711874576985, atol=eps_level)
    end

end

@testset "pointspacingmin" verbose = true begin
    eps_level = 1e-6
    @testset "Curve" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.75, 0.0, 0.0], [1.75, 0.0, 0.0]]
        r = pointspacingmin(V)
        @test isapprox(r, minimum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Single edge" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0]]
        e = LineFace{Int}([1, 2])
        r = pointspacingmin(e, V)
        @test isapprox(r, minimum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Edges" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.75, 0.0, 0.0], [1.75, 0.0, 0.0]]
        E = LineFace{Int}[[1, 2], [2, 3], [3, 4]]
        r = pointspacingmin(E, V)
        @test isapprox(r, minimum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Single face" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.25, 0.5, 0.0], [0, 0.5, 0.0], [0.0, 0.0, 0.0]]
        f = QuadFace{Int}(1, 2, 3, 4)
        r = pointspacingmin(f, V)
        @test isapprox(r, minimum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Faces" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.25, 0.5, 0.0], [0, 0.5, 0.0], [0.0, 0.0, 0.0]]
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(1, 2, 3, 4)]
        r = pointspacingmin(F, V)
        @test isapprox(r, minimum(norm.(diff(V, dims=1))), atol=eps_level)
    end
end

@testset "pointspacingmax" verbose = true begin
    eps_level = 1e-6
    @testset "Curve" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.75, 0.0, 0.0], [1.75, 0.0, 0.0]]
        r = pointspacingmax(V)
        @test isapprox(r, maximum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Single edge" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0]]
        e = LineFace{Int}([1, 2])
        r = pointspacingmax(e, V)
        @test isapprox(r, maximum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Edges" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.75, 0.0, 0.0], [1.75, 0.0, 0.0]]
        E = LineFace{Int}[[1, 2], [2, 3], [3, 4]]
        r = pointspacingmax(E, V)
        @test isapprox(r, maximum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Single face" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.25, 0.5, 0.0], [0, 0.5, 0.0], [0.0, 0.0, 0.0]]
        f = QuadFace{Int}(1, 2, 3, 4)
        r = pointspacingmax(f, V)
        @test isapprox(r, maximum(norm.(diff(V, dims=1))), atol=eps_level)
    end

    @testset "Faces" begin
        V = Point3{Float64}[[0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.25, 0.5, 0.0], [0, 0.5, 0.0], [0.0, 0.0, 0.0]]
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(1, 2, 3, 4)]
        r = pointspacingmax(F, V)
        @test isapprox(r, maximum(norm.(diff(V, dims=1))), atol=eps_level)
    end
end

@testset "extrudecurve" verbose = true begin
    eps_level = 1e-4

    r = 1.0
    nc = 16
    d = 3.0
    Vc = circlepoints(r, nc; dir=:acw)
    num_steps = 5

    @testset "Default behaviours" begin
        F, V = extrudecurve(Vc; extent=d)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)

        F, V = extrudecurve(Vc; extent=d, face_type=:tri)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)

        # Check num_steps = 2 handling 
        dSmall = pointspacingmean(Vc; close_loop=true)/2
        F, V = extrudecurve(Vc; extent=dSmall, face_type=:quad, close_loop=true)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, dSmall, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)
        @test length(V) == length(Vc)*2

        # Check num_steps = 3 when face_type is :tri
        dSmall = pointspacingmean(Vc; close_loop=true)/2
        F, V = extrudecurve(Vc; extent=dSmall, face_type=:tri, close_loop=true)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, dSmall, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)
        @test length(V) == length(Vc)*3
    end

    @testset "Direction (s) variations" begin
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)

        F, V = extrudecurve(Vc; extent=d, direction=:both, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, d/2, atol=eps_level) && isapprox(zMin, -d/2, atol=eps_level)

        F, V = extrudecurve(Vc; extent=d, direction=:negative, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, 0.0, atol=eps_level) && isapprox(zMin, -d, atol=eps_level)

        close_loop = false
        F, V = extrudecurve(Vc; extent=d, direction=:negative, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=close_loop, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, 0.0, atol=eps_level) && isapprox(zMin, -d, atol=eps_level)
    end

    @testset "Direction (n) variations" begin
        n=Vec{3,Float64}(0.0, 0.0, 1.0) # Upward
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=n, num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)

        n=Vec{3,Float32}(0.0, 0.0, 1.0) # Upward but Float32 (triggers conversion)
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=n, num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)

        n=Vec{3,Float64}(0.0, 0.0, -1.0) # Downward
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=n, num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, 0.0, atol=eps_level) && isapprox(zMin, -d, atol=eps_level)

        n = normalizevector(Vec{3,Float64}(1.0, 0.0, 1.0)) # 45 degree direction upward
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=n, num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)
        @test isapprox(zMax, sqrt(2.0)*d/2, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)
    end

    @testset "face_type=:quad" begin
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=true, face_type=:quad)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)

        @test F isa Vector{QuadFace{Int}}
        @test length(F) == nc*(num_steps-1)

        @test V isa Vector{Point3{Float64}}
        @test length(V) == num_steps*length(Vc)
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)
    end

    @testset "face_type=:tri" begin
        Vc = circlepoints(r, nc; dir=:acw)
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=true, face_type=:tri)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc*(num_steps-1))*2

        @test V isa Vector{Point3{Float64}}
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)
    end

    @testset "face_type=:forwardslash" begin
        Vc = circlepoints(r, nc; dir=:acw)
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=true, face_type=:forwardslash)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc*(num_steps-1))*2

        @test V isa Vector{Point3{Float64}}
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)
    end

    @testset "face_type=:quad2tri" begin
        Vc = circlepoints(r, nc; dir=:acw)
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=Vec{3,Float64}(0.0, 0.0, 1.0), num_steps=num_steps, close_loop=true, face_type=:quad2tri)
        z = [v[3] for v in V]
        zMax = maximum(z)
        zMin = minimum(z)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc*(num_steps-1))*2

        ind = round.(Int, range(1, length(V), 5))
        @test V isa Vector{Point3{Float64}}
        @test isapprox(zMax, d, atol=eps_level) && isapprox(zMin, 0.0, atol=eps_level)
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [-1.8369701987210297e-16, 1.0, 0.75], [-0.923879532511287, 0.3826834323650892, 1.5], [-0.3826834323650895, -0.9238795325112868, 2.25], [0.9238795325112867, -0.3826834323650897, 3.0]], atol=eps_level)
    end
end

@testset "meshgroup" verbose = true begin

    @testset "Errors" begin
        F = TriangleFace{Int}[[1, 2, 3]]
        @test_throws ArgumentError meshgroup(F; con_type=:wrong)
    end

    @testset "Single face" begin
        # Single triangle
        F = TriangleFace{Int}[[1, 2, 3]]
        C = meshgroup(F)
        @test C == [1]

        # Single triangle, edge connectivity
        F = TriangleFace{Int}[[1, 2, 3]]
        C = meshgroup(F; con_type=:e)
        @test C == [1]

        # Single quad
        F = QuadFace{Int}[[1, 2, 3, 4]]
        C = meshgroup(F)
        @test C == [1]
    end

    @testset "Two separate faces" begin
        # Two triangles separate
        F = TriangleFace{Int}[[1, 2, 3], [4, 5, 6]]
        C = meshgroup(F)
        @test C == [1, 2]

        # Two triangles, edge sharing 
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        C = meshgroup(F; con_type=:e)
        @test C == [1, 1]

        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4]]
        C = meshgroup(F; con_type=:v)
        @test C == [1, 1]

        # Two bow-tie triangles, node sharing 
        F = TriangleFace{Int}[[1, 2, 3], [3, 4, 5]]
        C = meshgroup(F; con_type=:e)
        @test C == [1, 2]

        F = TriangleFace{Int}[[1, 2, 3], [3, 4, 5]]
        C = meshgroup(F; con_type=:v)
        @test C == [1, 1]

        # Two quads
        F = QuadFace{Int}[[1, 2, 3, 4], [5, 6, 7, 8]]
        C = meshgroup(F)
        @test C == [1, 2]
    end

    @testset "Single group" begin
        # Single tetrahedron
        F, V = tetrahedron(1.0)
        C = meshgroup(F)
        @test C == ones(length(F))

        # Single cube
        F, V = cube(1.0)
        C = meshgroup(F)
        @test C == ones(length(F))
    end

    @testset "Two groups" begin
        # Three triangles two joined, one separate
        F = TriangleFace{Int}[[1, 2, 3], [2, 3, 4], [5, 6, 7]]
        C = meshgroup(F)
        @test C == [1, 1, 2]

        # Two tetrahedrons
        F, V = tetrahedron(1.0)
        n = length(F)
        F2 = map(f -> f .+ length(V), F)
        V2 = map(v -> Point{3,Float64}(2.0+v[1], v[2], v[3]), V)
        append!(F, F2)
        append!(V, V2)
        C = meshgroup(F)
        @test C == repeat(1:2, inner=n)

        # Two tetrahedrons
        F, V = cube(1.0)
        n = length(F)
        F2 = map(f -> f .+ length(V), F)
        V2 = map(v -> Point{3,Float64}(2.0+v[1], v[2], v[3]), V)
        append!(F, F2)
        append!(V, V2)
        C = meshgroup(F)
        @test C == repeat(1:2, inner=n)

        # Two tetrahedrons stop at first
        F, V = cube(1.0)
        n = length(F)
        F2 = map(f -> f .+ length(V), F)
        V2 = map(v -> Point{3,Float64}(2.0+v[1], v[2], v[3]), V)
        append!(F, F2)
        append!(V, V2)
        C = meshgroup(F; stop_at=1)
        @test C == append!(ones(length(F2)), zeros(length(F2)))
    end

end

@testset "distmarch" verbose = true begin
    eps_level = 1e-4

    @testset "Single face" begin
        # Single triangle
        F = TriangleFace{Int}[[1, 2, 3]]
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
        d, dd, l = distmarch(F, V, [1])
        @test isapprox(d, [0.0, 1.0, sqrt(2)], atol=eps_level)

        # Single triangle, un-used nodes
        F = TriangleFace{Int}[[1, 2, 3]]
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0],
            [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
        d, dd, l = distmarch(F, V, [1])
        r = [0.0, 1.0, sqrt(2), NaN, NaN]
        b = .!isnan.(r)
        @test isapprox(d[b], r[b], atol=eps_level) # Check reached entries
        @test all(isnan.(d[.!b])) # Now check NaNs

        # Single quad
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
        d, dd, l = distmarch(F, V, [1])
        @test isapprox(d, [0.0, 1.0, sqrt(2), 1.0], atol=eps_level)
    end

    @testset "Multi-face meshes" begin
        # Bowtie triangle set
        V = Point3{Float64}[[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0],
            [2.0, 1.0, 0.0], [2.0, -1.0, 0.0]]
        F = TriangleFace{Int}[TriangleFace(1, 2, 3), TriangleFace(5, 4, 3)]
        d, dd, l = distmarch(F, V, [1])
        @test isapprox(d, [0.0, 2.0, sqrt(2), 2*sqrt(2), 2*sqrt(2)], atol=eps_level)

        # Two disconnected triangles
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0],
            [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0]]
        F = TriangleFace{Int}[TriangleFace(1, 2, 3), TriangleFace(4, 5, 6)]
        d, dd, l = distmarch(F, V, [1])
        r = [0.0, 1.0, sqrt(2), NaN, NaN, NaN]
        b = .!isnan.(r)
        @test isapprox(d[b], r[b], atol=eps_level) # Check reached entries
        @test all(isnan.(d[.!b])) # Now check NaNs

        # Two disconnected quads
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]]
        F = QuadFace{Int}[QuadFace(1, 2, 3, 4), QuadFace(5, 6, 7, 8)]
        d, dd, l = distmarch(F, V, [1])
        r = [0.0, 1.0, sqrt(2), 1.0, NaN, NaN, NaN, NaN]
        b = .!isnan.(r)
        @test isapprox(d[b], r[b], atol=eps_level) # Check reached entries
        @test all(isnan.(d[.!b])) # Now check NaNs

        # Single cube
        r = sqrt(3)
        F, V = cube(r)
        d, dd, l = distmarch(F, V, [1])
        @test isapprox(d, [0.0, 2.0, 2.8284271247461903, 2.0, 2.0,
            2.8284271247461903, 4.82842712474619, 2.8284271247461903], atol=eps_level)

        # Triangulated sphere, distance should approximate π 
        r = 1.0
        F, V = geosphere(4, r)
        z = [v[3] for v in V]
        indStart = [findmin(z)[2]]
        d, dd, l = distmarch(F, V, indStart)
        @test isapprox(maximum(d), π, atol=0.01)

        # Quadrangulated sphere, distance should approximate π 
        r = 1.0
        F, V = subquadsphere(4, r)
        z = [v[3] for v in V]
        indStart = [findmin(z)[2]]
        d, dd, l = distmarch(F, V, indStart)
        @test isapprox(maximum(d), π, atol=0.01)
    end

    dist_stop = r/4.0
    r = 1.0
    F, V = subquadsphere(4, r)
    pointSpacing = pointspacingmax(F, V)
    d, dd, l = distmarch(F, V, [1]; dist_stop=dist_stop)
    @test maximum(d[.!isnan.(d)]) <= (dist_stop+pointSpacing)
end

@testset "distseedpoints" verbose=true begin
    F, V = geosphere(3, 1.0)
    for numPoints = 1:2:10
        ind, d, l = distseedpoints(F, V, numPoints)
        @test length(d) == length(V)
        @test length(l) == length(V)
        @test length(ind) == numPoints
        @test sort(unique(l)) == collect(1:numPoints)
    end

    # Check the use of initial seed points: equal lengths
    indSeed = [1, 2, length(V)]
    numPoints = length(indSeed)
    ind, d, l = distseedpoints(F, V, numPoints; indSeed=indSeed)
    @test ind == indSeed

    # Less points
    indSeed = [1, 2, length(V)]
    numPoints = length(indSeed)-1
    ind, d, l = distseedpoints(F, V, numPoints; indSeed=indSeed)
    @test ind == indSeed

    # More points
    indSeed = [1, 2, length(V)]
    numPoints = length(indSeed)+1
    ind, d, l = distseedpoints(F, V, numPoints; indSeed=indSeed)
    @test all([in(i, ind) for i in indSeed])
    @test length(ind) == numPoints
end

@testset "seedpoints2mesh" verbose=true begin
    F, V = geosphere(4, 1.0) # Fine mesh

    # Number of desired points
    numPoints = 250

    # Do distance marching based point seeding 
    ind, d, l = distseedpoints(F, V, numPoints)

    # Convert seeds to downsampled mesh 
    Fp, Vp = seedpoints2mesh(F, V, ind, l)

    @test isa(Fp, Vector{TriangleFace{Int}})
    @test isa(Vp, Vector{Point{3,Float64}})
    @test length(Vp) == numPoints
end

@testset "ray_triangle_intersect" verbose = true begin
    eps_level = 1e-4

    function raytrace_interp(F, V, indIntersect, B)
        VP = Vector{Point{3,Float64}}(undef, length(indIntersect))
        for (indexPoint, indexFace) in enumerate(indIntersect)
            v = Point{3,Float64}(0.0, 0.0, 0.0)
            for (i, j) in enumerate(collect(F[indexFace])) # For each node and corresponding barycentric coordinate/weight
                v += V[j] .* B[indexPoint][i] # Add contribution weighted by 
            end
            VP[indexPoint] = v
        end
        return VP
    end

    # Single cube
    r = sqrt(3)
    F, V = cube(r)
    F = quad2tri(F, V, convert_method=:forward)
    @testset "ray" begin
        # Use Float32 for rays to trigger/test conversion, output should match input point type regardless 
        ray_origin = Point3{Float32}(0.25, 0, 1.5) # Slightly off so we hit one triangle, not two at the edge
        ray_vector = Vec3{Float32}(0, 0, -1)

        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:ray, triSide=1)
        @test isapprox(P, Point3{Float64}[[0.25, 0.0, 1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)

        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:ray, triSide=0)
        @test isapprox(P, Point3{Float64}[[0.25, 0.0, -1.0], [0.25, 0.0, 1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)

        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:ray, triSide=-1)
        @test isapprox(P, Point3{Float64}[[0.25, 0.0, -1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)

        ray_origin = Point3{Float64}(0.0, 0.0, 1.5) # At centre so hits an edge between two triangles
        ray_vector = Vec3{Float64}(0.0, 0.0, -1)
        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:ray, triSide=0, tolEps=1e-3)
        @test isapprox(P, Point3{Float64}[[0.0, 0.0, -1.0], [0.0, 0.0, -1.0],
            [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)
    end

    @testset "line type" begin
        ray_origin = Point3{Float64}(0.25, 0.0, 1.5) # Slightly off so we hit one triangle, not two at the edge
        ray_vector = Vec3{Float64}(0.0, 0.0, -1.0) # Shorst so only one hit

        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:line, triSide=1)
        @test isapprox(P, Point3{Float64}[[0.25, 0.0, 1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)

        ray_vector = Vec3{Float64}(0.0, 0.0, -3.0) # Long so two hits potentially

        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:line, triSide=1)
        @test isapprox(P, Point3{Float64}[[0.25, 0.0, 1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)

        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:line, triSide=0)
        @test isapprox(P, Point3{Float64}[[0.25, 0.0, -1.0], [0.25, 0.0, 1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)

        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:line, triSide=-1)
        @test isapprox(P, Point3{Float64}[[0.25, 0.0, -1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)

        ray_origin = Point3{Float64}(0.0, 0.0, 1.5) # At centre so hits an edge between two triangles
        P, indIntersect, T, det_vals, B = ray_triangle_intersect(F, V, ray_origin, ray_vector; rayType=:line, triSide=0, tolEps=1e-3)
        @test isapprox(P, Point3{Float64}[[0.0, 0.0, -1.0], [0.0, 0.0, -1.0],
            [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]], atol=eps_level)
        @test isa(indIntersect, Vector{Int})

        VP = raytrace_interp(F, V, indIntersect, B)
        @test isapprox(P, VP, atol=eps_level)
    end
end

@testset "mesh_curvature_polynomial" verbose = true begin
    eps_level = 0.01

    @testset "Entangled quad, singular warning" begin

        F = [QuadFace{Int}(1, 2, 4, 3)] # Note 4,3 rather than 3,4 causing the twisted/entangled quad
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
        K1, K2, U1, U2, H, G = mesh_curvature_polynomial(F, V) # Should trigger singular matrix warning 
        @test all(isnan.(K1)) # Should result in all NaN output       
    end

    # A sphere has constant curvature. Both K1 and K2 are equivalent. curvature is 1/r 
    @testset "Triangulated sphere" begin
        r = 10
        k_true = 1.0/r
        F, V = geosphere(3, r)
        K1, K2, U1, U2, H, G = mesh_curvature_polynomial(F, V)
        @test isapprox(mean(K1), k_true, atol=eps_level)
        @test isapprox(mean(K2), k_true, atol=eps_level)
        @test isapprox(mean(H), k_true, atol=eps_level)
        @test isapprox(sqrt(abs(mean(G))), k_true, atol=eps_level)
    end

    @testset "Quadrangulated sphere" begin
        r = 10
        k_true = 1.0/r
        F, V = subquadsphere(4, r)
        K1, K2, U1, U2, H, G = mesh_curvature_polynomial(F, V)
        @test isapprox(mean(K1), k_true, atol=eps_level)
        @test isapprox(mean(K2), k_true, atol=eps_level)
        @test isapprox(mean(H), k_true, atol=eps_level)
        @test isapprox(sqrt(abs(mean(G))), k_true, atol=eps_level)
    end

    @testset "Cube" begin
        r = 2
        F, V = cube(r)
        F, V = subquad(F, V, 2; method=:linear)
        K1, K2, U1, U2, H, G = mesh_curvature_polynomial(F, V)

        # Check if mesh input functions the same        
        K1m, K2m, U1m, U2m, Hm, Gm = mesh_curvature_polynomial(GeometryBasics.Mesh(V, F))
        @test K1==K1m
        @test K2==K2m
    end

    # For a cylinder k1=1/r while k2=0, hence H = 1/(2*R)
    @testset "Cylinder" begin
        r = 25
        s = r/10
        nc = round(Int, (2*pi*r)/s)
        d = r*2
        Vc = circlepoints(r, nc; dir=:acw)
        num_steps = round(Int, d/s)
        num_steps = num_steps + Int(iseven(num_steps))
        F, V = extrudecurve(Vc; extent=d, direction=:positive, n=[0.0, 0.0, 1.0], num_steps=num_steps, close_loop=true, face_type=:quad)
        K1, K2, U1, U2, H, G = mesh_curvature_polynomial(F, V)
        @test isapprox(mean(K1), 1.0/r, atol=eps_level)
        @test isapprox(mean(K2), 0.0, atol=eps_level)
        @test isapprox(mean(H), 1.0/(2*r), atol=eps_level)
        @test isapprox(sqrt(abs(mean(G))), 0.0, atol=eps_level)
    end
end

@testset "separate_vertices" verbose = true begin
    @testset "Single face" begin
        # Single triangle
        F = TriangleFace{Int}[[1, 2, 3]]
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
        Fn, Vn = separate_vertices(F, V)
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == length(F)*length(F[1])

        # Single triangle, un-used nodes
        F = TriangleFace{Int}[[1, 2, 3]]
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0],
            [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
        Fn, Vn = separate_vertices(F, V)
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == length(F)*length(F[1])

        # Single quad
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = Point3{Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
        Fn, Vn = separate_vertices(F, V)
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == length(F)*length(F[1])
    end

    @testset "Quadrilateral face mesh" begin
        F, V = cube(1.0)
        Fn, Vn = separate_vertices(F, V)
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == length(F)*length(F[1])
    end

    @testset "Quadrilateral face mesh with scale factor" begin
        F, V = cube(1.0)
        Fn, Vn = separate_vertices(F, V; scaleFactor=0.5)

        ind = round.(Int, range(1, length(Vn), 5))
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == length(F)*length(F[1])
        @test Vn[ind] == Point{3,Float64}[[-0.2886751345948129, -0.2886751345948129, -0.5773502691896258], [-0.2886751345948129, 0.2886751345948129, 0.5773502691896258], [0.2886751345948129, -0.5773502691896258, -0.2886751345948129], [0.5773502691896258, -0.2886751345948129, 0.2886751345948129], [-0.5773502691896258, -0.2886751345948129, -0.2886751345948129]]
    end

    @testset "Triangulated mesh" begin
        F, V = tetrahedron(1.0)
        Fn, Vn = separate_vertices(F, V)
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == length(F)*length(F[1])
    end

    @testset "Mixed mesh" begin
        F1, V1 = cube(1.0)
        F2, V2 = tetrahedron(1.0)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        Fn, Vn = separate_vertices(F, V)

        ind = round.(Int, range(1, length(Vn), 5))
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == sum([length(f) for f in F])
        @test Vn[ind] == Point{3,Float64}[[-0.5773502691896258, -0.5773502691896258, -0.5773502691896258], [-0.5773502691896258, -0.5773502691896258, 0.5773502691896258], [0.5773502691896258, -0.5773502691896258, 0.5773502691896258], [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]]
    end

    @testset "Mixed mesh with scale factor" begin
        F1, V1 = cube(1.0)
        F2, V2 = tetrahedron(1.0)
        F = [F1; [f .+ length(V1) for f in F2]]
        V = [V1; V2]
        Fn, Vn = separate_vertices(F, V; scaleFactor=2.0)

        ind = round.(Int, range(1, length(Vn), 5))
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == sum([length(f) for f in F])
        @test Vn[ind] == Point{3, Float64}[[-1.1547005383792517, -1.1547005383792517, -0.5773502691896258], [-1.1547005383792517, -0.5773502691896258, 1.1547005383792517], [0.5773502691896258, -1.1547005383792517, 1.1547005383792517], [0.0, 0.3142696805273545, 1.8888888888888888], [0.27216552697590873, -0.15713484026367724, 1.8888888888888888]]
    end

    @testset "Mesh" begin
        F, V = tetrahedron(1.0)
        M = GeometryBasics.Mesh(V, F)
        Mn = separate_vertices(M)
        Fn = faces(Mn)
        Vn = coordinates(Mn)
        @test Vn isa Vector{Point3{Float64}}
        @test typeof(Fn) == typeof(F)
        @test length(Fn) == length(F)
        @test length(Vn) == length(F)*length(F[1])
    end

end

@testset "curve_length" verbose = true begin
    eps_level = 1e-6
    r = 2.25
    nc = 10
    V = circlepoints(r, nc; dir=:cw)
    length_true = collect(range(0, (nc*2.0*r*sin(0.5*((2.0*pi)/nc))), nc+1))
    L = curve_length(V; close_loop=false)
    @test isapprox(L, length_true[1:(end-1)], atol=eps_level)

    L = curve_length(V; close_loop=true)
    @test isapprox(L, length_true, atol=eps_level)
    @test L isa Vector{Float64}
end

@testset "evenly_sample" verbose = true begin
    eps_level = 1e-4

    # Even sampling should be nearly perfect for a linear curve 
    @testset "Evenly upsampling linear curve" begin
        # Example linear curve raw
        X = range(0, 10, 5)
        V = [Point{3,Float64}(x, 2.0*x, 0.0) for x in X]

        # Create true evenly upsampled data 
        n = 20
        Xt = range(0, 10, n)
        Vt = [Point{3,Float64}(x, 2.0*x, 0.0) for x in Xt]

        # Resample using evenly_sample
        Vi = evenly_sample(V, n; niter=5)

        @test sum(norm.(Vi-Vt)) < eps_level # Correct and even spacing
        @test typeof(V) == typeof(Vi) # Did not manipulate input type
        @test length(Vi) == n # Correct length
    end

    # Even sampling should be nearly perfect for downsampling
    @testset "Evenly downsampling circular curve" begin
        # Example circle curve raw
        r = 2.25
        nc = 100
        V = [Point{3,Float64}(r*cos(t), r*sin(t), 0) for t in range(0.0, 2.0*π, nc)]

        # Create true evenly upsampled data 
        n = 10
        Vt = [Point{3,Float64}(r*cos(t), r*sin(t), 0) for t in range(0.0, 2.0*π, n)]

        # Resample using evenly_sample
        Vi = evenly_sample(V, n; niter=5)

        @test sum(norm.(Vi-Vt)) < eps_level # Correct and even spacing
        @test typeof(V) == typeof(Vi) # Did not manipulate input type
        @test length(Vi) == n # Correct length
    end

    @testset "Closed loop" begin
        r = 2.0
        nc = 6
        V = circlepoints(r, nc)
        n = 25
        Vi = evenly_sample(V, n; niter=5, close_loop=true)
        @test typeof(V) == typeof(Vi) # Did not manipulate input type
        @test length(Vi) == n # Correct length
    end
end

@testset "Comodo._integrate_segment" verbose = true begin
    eps_level = 1e-6
    r = 3.25
    nc = 1000
    V = circlepoints(r, nc)
    S, _, D = Comodo.make_geospline(V; rtol=1e-8, niter=10, spline_order=4, close_loop=true)
    dS = BSplineKit.Derivative() * S  # spline derivative
    L = Comodo._integrate_segment(dS, 0.0, D, 1e-8)
    @test isapprox(L, 2.0*pi*r, atol=eps_level)
end

@testset "make_geospline" verbose = true begin
    eps_level = 1e-6
    r = 3.25
    nc = 10
    V = circlepoints(r, nc)
    S, L, D = make_geospline(V; rtol=1e-8, niter=10, spline_order=4, close_loop=true)

    @test isa(S, SplineInterpolation)
    @test isapprox(V, S.(L), atol=eps_level)

    S, L, D = make_geospline(V; rtol=1e-8, niter=10, spline_order=4, close_loop=false)

    @test isa(S, SplineInterpolation)
    @test isapprox(V, S.(L), atol=eps_level)
end

@testset "evenly_space" verbose = true begin
    eps_level = 1e-1
    eps_level2 = 1e-6

    pointSpacing=0.05

    n = 5
    r = 3.0
    V = circlepoints(r, n; dir=:acw)

    # Nothing for point spacing
    Vn = evenly_space(V, nothing; close_loop=false, spline_order=4)
    @test isapprox(pointspacingmean(Vn; close_loop=false), pointspacingmean(V; close_loop=false), atol=eps_level)

    # Specified point spacing 
    Vn = evenly_space(V, pointSpacing; close_loop=false, spline_order=4)
    @test isapprox(pointspacingmean(Vn; close_loop=false), pointSpacing, atol=eps_level)

    # Must points in open curve
    must_points = [2]
    Vn = evenly_space(V, pointSpacing; close_loop=false, spline_order=4, must_points=must_points)
    @test isapprox(pointspacingmean(Vn; close_loop=false), pointSpacing, atol=eps_level)
    d = mindist(V, Vn)
    @test isapprox(sum(d[must_points]), 0.0, atol=eps_level)

    # Using a single must point
    must_points = [1] # This tests and empty must_points vector
    Vn = evenly_space(V, pointSpacing; close_loop=true, spline_order=4, must_points=must_points) # Returns points and spline interpolation object
    @test isapprox(pointspacingmean(Vn; close_loop=true), pointSpacing, atol=eps_level)

    must_points = [1, 2, 3]
    Vn = evenly_space(V, pointSpacing; close_loop=true, spline_order=4, must_points=must_points) # Returns points and spline interpolation object
    @test isapprox(pointspacingmean(Vn; close_loop=true), pointSpacing, atol=eps_level)
    d = mindist(V, Vn)
    @test isapprox(sum(d[must_points]), 0.0, atol=eps_level)

    r = 1000
    nc = 1000
    V = circlepoints(r, nc)
    pointSpacing = 1
    Vn = evenly_space(V, pointSpacing; close_loop=true)
    @test isapprox(pointspacingmean(Vn; close_loop=true), pointSpacing, atol=eps_level)
    @test length(Vn) == ceil(Int, (2.0*pi*r)/pointSpacing)
end

@testset "invert_faces" begin
    # Single face
    F = TriangleFace{Int}[[1, 2, 3]]
    F_inv = TriangleFace{Int}[[3, 2, 1]]
    @test invert_faces(F)==F_inv

    # Two face
    F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(4, 5, 6)]
    F_inv = [TriangleFace{Int}(3, 2, 1), TriangleFace{Int}(6, 5, 4)]
    @test invert_faces(F)==F_inv
end

@testset "invert_faces!" begin
    # Single face
    F = TriangleFace{Int}[[1, 2, 3]]
    F_inv = TriangleFace{Int}[[3, 2, 1]]
    invert_faces!(F)
    @test F == F_inv

    # Two face
    F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(4, 5, 6)]
    F_inv = [TriangleFace{Int}(3, 2, 1), TriangleFace{Int}(6, 5, 4)]
    invert_faces!(F)
    @test F == F_inv
end

@testset "kabsch_rot" begin
    eps_level = 1e-6

    _, V1 = cube(sqrt(3))
    R_true = RotXYZ(0.25*π, 0.25*π, 0.25*π)
    V2 = [R_true*v for v in V1]
    R_kabsch_forward = kabsch_rot(V1, V2)
    R_kabsch_backward = kabsch_rot(V2, V1)
    V1r = [R_kabsch_backward*v for v in V2]
    @test isapprox(R_kabsch_forward, R_true, atol=eps_level) # Able to retrieve forward rotation
    @test isapprox(V1r, V1, atol=eps_level) # Check if backward rotation is successful   
end

@testset "sweeploft" verbose = true begin
    eps_level = 1e-6

    # Define guide curve
    nc = 25 # Number of points on guide curve
    P = Vector{Point{3,Float64}}(undef, 4)
    P[1] = Point{3,Float64}(0.0, 0.0, 0.0)
    P[2] = Point{3,Float64}(1.0, 0.0, 0.0)
    P[3] = Point{3,Float64}(1.0, 1.0, 0.0)
    P[4] = Point{3,Float64}(1.0, 1.0, 1.0)
    Vc = nbezier(P, nc) # Get Bezier fit points
    Vc = [vc .* 10 for vc in Vc]
    Vc = evenly_sample(Vc, nc)

    # Define section curves
    np = 20 # Number of section points    
    V1 = circlepoints(2.0, np; dir=:acw)
    V1 = evenly_sample(V1, np)
    Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
    V1 = [Q*v for v in V1] # Rotate the coordinates

    V2 = circlepoints(2.0, np; dir=:acw)
    V2 = evenly_sample(V2, np)
    V2 = [v2 .+ Vc[end] for v2 in V2]

    @testset "reversed" begin
        F, V = sweeploft(Vc, V1, V2; face_type=:quad, num_twist=0, close_loop=true)
        Fr, Vr = sweeploft(Vc, reverse(V1), reverse(V2); face_type=:quad, num_twist=0, close_loop=true)

        @test F == Fr
        @test isa(F, Vector{QuadFace{Int}})
        @test length(Vr) == nc*np
        @test length(Vr) == length(V)
        @test isa(V, Vector{Point3{Float64}})
    end

    @testset "quad" begin
        F, V = sweeploft(Vc, V1, V2; face_type=:quad, num_twist=0, close_loop=true)
        @test length(F) == (nc-1)*np
        @test isa(F, Vector{QuadFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})

        F, V = sweeploft(Vc, V1, V2; face_type=:quad, num_twist=1, close_loop=false)
        @test length(F) == (nc-1)*(np-1)
        @test isa(F, Vector{QuadFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})
    end

    @testset "forwardslash" begin
        F, V = sweeploft(Vc, V1, V2; face_type=:forwardslash, num_twist=0, close_loop=true)
        @test length(F) == (nc-1)*np*2
        @test isa(F, Vector{TriangleFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})

        F, V = sweeploft(Vc, V1, V2; face_type=:forwardslash, num_twist=1, close_loop=false)
        @test length(F) == (nc-1)*(np-1)*2
        @test isa(F, Vector{TriangleFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})
    end

    @testset "tri" begin
        F, V = sweeploft(Vc, V1, V2; face_type=:tri, num_twist=0, close_loop=true)
        @test length(F) == (nc-1)*np*2
        @test isa(F, Vector{TriangleFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})

        F, V = sweeploft(Vc, V1, V2; face_type=:tri, num_twist=1, close_loop=false)
        @test length(F) == (nc-1)*(np-1)*2
        @test isa(F, Vector{TriangleFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})
    end

    @testset "quad2tri" begin
        F, V = sweeploft(Vc, V1, V2; face_type=:quad2tri, num_twist=0, close_loop=true)
        @test length(F) == (nc-1)*np*2
        @test isa(F, Vector{TriangleFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})

        F, V = sweeploft(Vc, V1, V2; face_type=:quad2tri, num_twist=1, close_loop=false)
        @test length(F) == (nc-1)*(np-1)*2
        @test isa(F, Vector{TriangleFace{Int}})
        @test length(V) == nc*np
        @test isa(V, Vector{Point3{Float64}})
    end
end

@testset "revolvecurve" verbose = true begin
    eps_level = 1e-6
    nc = 5
    t = range(1.0, 2.0, nc)
    Vc = [Point3(tt, 0.0, 0.0) for tt in t]
    n = Vec{3,Float64}(0.0, 0.0, 1.0)
    rMax = 0.0
    rMin = Inf
    for v in Vc
        typeof(n)
        typeof(v)
        rNow = dot(normalizevector(cross(cross(n, v), n)), v)
        if !isnan(rNow)
            rMax = max(rMax, rNow)
            rMin = min(rMin, rNow)
        else
            rMin = 0.0
        end
    end

    num_steps = 6
    close_loop = false

    ind = round.(Int, range(1, nc*num_steps, 5))

    θ = 1.0*π

    # Check if revolved line which is orthogonal to n yields zero dot product 
    # with n, and check if this is rotation invariant. 
    @testset "Rotation invariance" begin
        _, VN = geosphere(3, 1.0)   # Create point on a sphere
        b = zeros(Bool, length(VN))
        for i in eachindex(VN)
            m = VN[i] # Current rotation axis
            Q = rotation_between(n, m) # Rotation matrix to rotate Vc orthogonal to m       
            F1, V1 = revolvecurve([Q*v for v in Vc]; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=:quad)

            d = sum([dot(m, v) for v in V1])
            b[i]=isapprox(d, 0.0, atol=eps_level)
        end
        @test all(b)
    end

    @testset "Direction (s) variations" begin
        face_type = :quad
        close_loop = true

        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=n, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)
        ϕ = [atan(v[2], v[1]) for v in V]
        @test isapprox(minimum(ϕ), 0.0, atol=eps_level)
        @test isapprox(maximum(ϕ), π, atol=eps_level)

        F, V = revolvecurve(Vc; extent=θ, direction=:both, n=n, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)
        ϕ = [atan(v[2], v[1]) for v in V]
        @test isapprox(minimum(ϕ), -π/2, atol=eps_level)
        @test isapprox(maximum(ϕ), π/2, atol=eps_level)


        F, V = revolvecurve(Vc; extent=θ, direction=:negative, n=n, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)
        ϕ = [atan(v[2], v[1]) for v in V]
        @test isapprox(minimum(ϕ), -π, atol=eps_level)
        @test isapprox(maximum(ϕ), 0.0, atol=eps_level)
    end

    @testset "0 for num_steps" begin
        face_type = :quad
        close_loop = true
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=n, num_steps=0, periodicity=(close_loop, false), face_type=face_type)
        @test length(V)/nc == ceil(Int, (2*θ)/pointspacingmean(Vc))
    end

    m = [-0.7838430424199713, 0.08108629344330351, -0.6156420208736807]
    @testset "quad" begin
        face_type = :quad
        close_loop = true
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{QuadFace{Int}}
        @test length(F) == nc*(num_steps-1)
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.3895382699842485, -0.5610059631967796, 0.06675107120365813],
            [0.4952560260691301, -0.6687100711803323, 0.5545703826785278], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573],
            [0.4576396606007882, -0.2542357078046306, 1.930266858732822]], atol=eps_level)

        face_type = :quad
        close_loop = false
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{QuadFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.3895382699842485, -0.5610059631967796, 0.06675107120365813],
            [0.4952560260691301, -0.6687100711803323, 0.5545703826785278], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573],
            [0.4576396606007882, -0.2542357078046306, 1.930266858732822]], atol=eps_level)
    end

    @testset "forwardslash" begin
        face_type = :forwardslash
        close_loop = true
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.3895382699842485, -0.5610059631967796, 0.06675107120365813],
            [0.4952560260691301, -0.6687100711803323, 0.5545703826785278], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573],
            [0.4576396606007882, -0.2542357078046306, 1.930266858732822]], atol=eps_level)

        face_type = :forwardslash
        close_loop = false
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.3895382699842485, -0.5610059631967796, 0.06675107120365813],
            [0.4952560260691301, -0.6687100711803323, 0.5545703826785278], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573],
            [0.4576396606007882, -0.2542357078046306, 1.930266858732822]], atol=eps_level)
    end

    @testset "quad2tri" begin
        face_type = :quad2tri
        close_loop = true
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.3895382699842485, -0.5610059631967796, 0.06675107120365813],
            [0.4952560260691301, -0.6687100711803323, 0.5545703826785278], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573],
            [0.4576396606007882, -0.2542357078046306, 1.930266858732822]], atol=eps_level)

        face_type = :quad2tri
        close_loop = false
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.3895382699842485, -0.5610059631967796, 0.06675107120365813],
            [0.4952560260691301, -0.6687100711803323, 0.5545703826785278], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573],
            [0.4576396606007882, -0.2542357078046306, 1.930266858732822]], atol=eps_level)
    end

    @testset "tri" begin
        face_type = :tri
        close_loop = true
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == nc*(num_steps-1)*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.4977812873924417, -0.6047075146776881, 0.0719508829097402], [0.5450507895597763, -0.7359445076848767, 0.6103288178934885], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573], [0.3432297454505914, -0.190676780853473, 1.4477001440496169]], atol=eps_level)

        face_type = :tri
        close_loop = false
        F, V = revolvecurve(Vc; extent=θ, direction=:positive, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)

        @test F isa Vector{TriangleFace{Int}}
        @test length(F) == (nc-1)*(num_steps-1)*2
        @test V isa Vector{Point3{Float64}}
        @test length(V) == nc*num_steps
        @test isapprox(V[ind], Point{3,Float64}[[1.0, 0.0, 0.0], [1.5053331258162692, -0.6077564601298445, 0.07231366047062965], [0.4952560260691301, -0.6687100711803323, 0.5545703826785278], [0.45369147546634303, -0.7152667193399468, 1.2379650904988573], [0.4576396606007882, -0.2542357078046306, 1.930266858732822]], atol=eps_level)
    end

    @testset "errors" begin
        face_type = :tri
        close_loop = true
        direction = :wrong
        @test_throws Exception revolvecurve(Vc; extent=θ, direction=:direction, n=m, num_steps=num_steps, periodicity=(close_loop, false), face_type=face_type)
    end
end

@testset "batman" verbose = true begin
    eps_level = 1e-6

    n = 50 # Number of points, first testing an even number
    V = batman(n; stepwise=false)
    ind = round.(Int, range(1, length(V), 5))

    @test length(V) == n # Correct length
    @test isa(V, Vector{Point{3,Float64}}) # Correct type
    # Correct coordinates for this case 
    @test isapprox(V[ind], Point{3,Float64}[[0.0, -0.687443, 0.0], [0.9961732995190227, -0.15334556390045243, 0.0], [-8.916478666520788e-16, 0.364101, 0.0], [-0.97482144516799, -0.024493920162248425, 0.0], [-0.02713585189238325, -0.5593692180912841, 0.0]], atol=eps_level)

    # Check errors
    @test_throws Exception batman(n; dir=:wrong)

    V = batman(n; dir=:cw, stepwise=false)
    @test length(V) == n # Correct length
    @test isa(V, Vector{Point{3,Float64}})

    V = batman(n; dir=:acw, stepwise=true)
    @test length(V) >= n # Correct length
    @test isa(V, Vector{Point{3,Float64}})
    # Correct coordinates for this case 
    @test isapprox(V[ind], Point{3,Float64}[[0.0, -0.687443, 0.0], [1.0, -0.272263, 0.0], [0.0982524301063124, 0.39017280303961077, 0.0], [-0.5119832974662458, 0.2798949437839214, 0.0], [-0.6072896187419142, -0.08351246909137351, 0.0]], atol=eps_level)
end

@testset "tridisc" verbose = true begin
    eps_level = 1e-6
    r = 2.0

    # Test for unrefined hexagon triangulation 
    n = 0
    F, V = tridisc(r, n)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 7
    @test isapprox(maximum(norm.(V)), r, atol=eps_level)

    # Test for defaults    
    F, V = tridisc()
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 7
    @test isapprox(maximum(norm.(V)), 1.0, atol=eps_level)

    # Test for refined hexagon triangulation 
    n = 1
    F, V = tridisc(r, n)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 19
    @test isapprox(maximum(norm.(V)), r, atol=eps_level)

    # Test behaviour with optional input parameters
    n = 2
    F, V = tridisc(r, n; ngon=5, method=:linear, orientation=:up)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 51
    @test isapprox(maximum(norm.(V)), r, atol=eps_level)

    F, V = tridisc(r, n; ngon=6, method=:linear, orientation=:up)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 61
    @test isapprox(maximum(norm.(V)), r, atol=eps_level)

    F, V = tridisc(r, n; ngon=6, method=:Loop, orientation=:up)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 61
    @test isapprox(maximum(norm.(V)), r, atol=eps_level)

    F, V = tridisc(r, n; ngon=6, method=:linear, orientation=:up)
    @test isapprox(sum(facenormal(F, V) .- Vec{3,Float64}(0.0, 0.0, 1.0)), Vec{3,Float64}(0.0, 0.0, 0.0), atol=eps_level)

    F, V = tridisc(r, n; ngon=6, method=:linear, orientation=:down)
    @test isapprox(sum(facenormal(F, V) .- Vec{3,Float64}(0.0, 0.0, -1.0)), Vec{3,Float64}(0.0, 0.0, 0.0), atol=eps_level)

    # Check errors
    @test_throws Exception tridisc(r, n; ngon=6, method=:linear, orientation=:wrong)

end

@testset "regiontrimesh" verbose = true begin
    n1 = 120
    r1 = 20.0
    V1 = circlepoints(r1, n1)

    n2 = 100
    r2 = 12.0
    V2 = circlepoints(r2, n2)
    V2 = [Point{3,Float64}(v[1]+6, v[2], v[3]) for v in V2]

    n3 = 30
    r3 = 4
    V3 = circlepoints(r3, n3)
    V3 = [Point{3,Float64}(v[1]-14, v[2], v[3]) for v in V3]

    n4 = 50
    r4 = 7
    V4 = circlepoints(r4, n4)
    V4 = [Point{3,Float64}(v[1]+9, v[2], v[3]) for v in V4]

    n5 = 40
    r5 = 3
    V5 = circlepoints(r5, n5)
    V5 = [Point{3,Float64}(v[1]-2, v[2], v[3]) for v in V5]

    @testset "2D input" begin
        V1_2D = [Point{2,Float64}(v) for v in V1]
        VT = (V1_2D,) # Curves
        R = ([1],) # Regions 
        P = (1.0) # Point spacings

        F, V, C = regiontrimesh(VT, R, P)
        @test isa(F, Vector{TriangleFace{Int}})
        @test isa(V, Vector{Point{3,Float64}})
        @test isa(C, Vector{Float64})
        @test length(F) == length(C) # Color length matches faces
    end

    @testset "3D input" begin
        VT = (V1, V2, V3, V4, V5) # Curves
        R = ([1, 2, 3], [2, 4, 5], [5]) # Regions 
        P = (1, 0.75, 0.5)  # Point spacings

        F, V, C = regiontrimesh(VT, R, P)

        @test isa(F, Vector{TriangleFace{Int}})
        @test isa(V, Vector{Point{3,Float64}})
        @test isa(C, Vector{Float64})
        @test length(F) == length(C) # Color length matches faces

        # Single region case which should trigger treatment of an "on boundary point"
        n = 50
        r = 2.0
        V = circlepoints(r, n; dir=:acw)
        pointSpacing = pointspacingmean(V)

        VT = (V,)
        R = ([1],)
        P = (pointSpacing)
        F, V, C = regiontrimesh(VT, R, P)
        @test isa(F, Vector{TriangleFace{Int}})
        @test isa(V, Vector{Point{3,Float64}})
        @test isa(C, Vector{Float64})
        @test length(F) == length(C)

        # Test Cartesian grid type
        w = 40.0
        h = 20.0
        pointSpacing = 2.0
        V1 = rectanglepoints(w, h, pointSpacing; dir=:acw)
        VT = (V1,)
        R = ([1],)
        P = (pointSpacing)
        gridtYpe = :Cartesian
        numSmoothSteps = 0
        F, V, C = regiontrimesh(VT, R, P; gridtype=gridtYpe, numSmoothSteps=numSmoothSteps)

        @test isa(F, Vector{TriangleFace{Int}})
        @test isa(V, Vector{Point{3,Float64}})
        @test isa(C, Vector{Float64})
        @test length(F) == length(C) # Color length matches faces

        # A = edgeangles(F,V; deg = true)
        # @test isapprox(A[1], [45.0, 45.0, 90.0], atol=1e-6)
    end
end

@testset "scalesimplex" verbose = true begin
    eps_level = 1e-6

    Fq, Vq = cube(sqrt(3))

    Ft, Vt = tetrahedron(1.0)

    @testset "Single scaling value applied to quads" begin
        Fs, Vs = scalesimplex(Fq, Vq, 0.5)
        @test typeof(Fq) == typeof(Fs)
        @test typeof(Vq) == typeof(Vs)
        @test length(Fq) == length(Fs)
        @test length(Vs) == length(Fq)*length(Fq[1])
        @test isapprox(Vs, Point{3,Float64}[[-0.5, -0.5, -1.0], [-0.5, 0.5, -1.0], [0.5, 0.5, -1.0], [0.5, -0.5, -1.0], [0.5, -0.5, 1.0], [0.5, 0.5, 1.0], [-0.5, 0.5, 1.0], [-0.5, -0.5, 1.0], [0.5, -1.0, 0.5], [-0.5, -1.0, 0.5], [-0.5, -1.0, -0.5], [0.5, -1.0, -0.5], [-0.5, 1.0, 0.5], [0.5, 1.0, 0.5], [0.5, 1.0, -0.5], [-0.5, 1.0, -0.5], [1.0, 0.5, 0.5], [1.0, -0.5, 0.5], [1.0, -0.5, -0.5], [1.0, 0.5, -0.5], [-1.0, -0.5, 0.5], [-1.0, 0.5, 0.5], [-1.0, 0.5, -0.5], [-1.0, -0.5, -0.5]], atol=eps_level)
    end

    @testset "Per face scaling value applied to quads" begin
        Fs, Vs = scalesimplex(Fq, Vq, 0.5*ones(length(Fq)))
        @test typeof(Fq) == typeof(Fs)
        @test typeof(Vq) == typeof(Vs)
        @test length(Fq) == length(Fs)
        @test length(Vs) == length(Fq)*length(Fq[1])
        @test isapprox(Vs, Point{3,Float64}[[-0.5, -0.5, -1.0], [-0.5, 0.5, -1.0], [0.5, 0.5, -1.0], [0.5, -0.5, -1.0], [0.5, -0.5, 1.0], [0.5, 0.5, 1.0], [-0.5, 0.5, 1.0], [-0.5, -0.5, 1.0], [0.5, -1.0, 0.5], [-0.5, -1.0, 0.5], [-0.5, -1.0, -0.5], [0.5, -1.0, -0.5], [-0.5, 1.0, 0.5], [0.5, 1.0, 0.5], [0.5, 1.0, -0.5], [-0.5, 1.0, -0.5], [1.0, 0.5, 0.5], [1.0, -0.5, 0.5], [1.0, -0.5, -0.5], [1.0, 0.5, -0.5], [-1.0, -0.5, 0.5], [-1.0, 0.5, 0.5], [-1.0, 0.5, -0.5], [-1.0, -0.5, -0.5]], atol=eps_level)
    end

    @testset "Per face scaling value applied to quads" begin
        Fs, Vs = scalesimplex(Fq, Vq, 0.5*ones(length(Vq)))
        @test typeof(Fq) == typeof(Fs)
        @test typeof(Vq) == typeof(Vs)
        @test length(Fq) == length(Fs)
        @test length(Vs) == length(Fq)*length(Fq[1])
        @test isapprox(Vs, Point{3,Float64}[[-0.5, -0.5, -1.0], [-0.5, 0.5, -1.0], [0.5, 0.5, -1.0], [0.5, -0.5, -1.0], [0.5, -0.5, 1.0], [0.5, 0.5, 1.0], [-0.5, 0.5, 1.0], [-0.5, -0.5, 1.0], [0.5, -1.0, 0.5], [-0.5, -1.0, 0.5], [-0.5, -1.0, -0.5], [0.5, -1.0, -0.5], [-0.5, 1.0, 0.5], [0.5, 1.0, 0.5], [0.5, 1.0, -0.5], [-0.5, 1.0, -0.5], [1.0, 0.5, 0.5], [1.0, -0.5, 0.5], [1.0, -0.5, -0.5], [1.0, 0.5, -0.5], [-1.0, -0.5, 0.5], [-1.0, 0.5, 0.5], [-1.0, 0.5, -0.5], [-1.0, -0.5, -0.5]], atol=eps_level)
    end

    @testset "Single scaling value applied to triangles" begin
        Fs, Vs = scalesimplex(Ft, Vt, 0.5)
        @test typeof(Ft) == typeof(Fs)
        @test typeof(Vt) == typeof(Vs)
        @test length(Ft) == length(Fs)
        @test length(Vs) == length(Ft)*length(Ft[1])
        @test isapprox(Vs, Point{3,Float64}[[-0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.0, -0.15713484026367724, 0.5555555555555556],
            [0.0, 0.47140452079103173, -0.3333333333333333],
            [0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [-0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [0.13608276348795437, 0.07856742013183862, 0.5555555555555556],
            [0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [-0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.07856742013183862, 0.5555555555555556]], atol=eps_level)
    end
end

@testset "subcurve" verbose = true begin
    eps_level = 1e-6

    t = range(0.0, 2*π, 5)
    V = [Point{3,Float32}(ti, cos(ti), 0.0) for ti in t] # Data values

    n = 1
    Vn = subcurve(V, n)
    @test typeof(V) == typeof(Vn)
    @test length(Vn) == length(V) + (length(V)-1)*n

    t = range(0.0, 2*π, 5)
    V = [Point{3,Float64}(ti, cos(ti), 0.0) for ti in t] # Data values

    n = 2
    Vn = subcurve(V, n)
    @test typeof(V) == typeof(Vn)
    @test length(Vn) == length(V) + (length(V)-1)*n

    @test isapprox(Vn, Point{3,Float64}[[0.0, 1.0, 0.0], [0.5235987755982988, 0.6666666666666667, 0.0],
        [1.0471975511965976, 0.3333333333333334, 0.0], [1.5707963267948966, 6.123233995736766e-17, 0.0],
        [2.0943951023931953, -0.33333333333333326, 0.0], [2.617993877991494, -0.6666666666666666, 0.0],
        [3.141592653589793, -1.0, 0.0], [3.6651914291880923, -0.6666666666666667, 0.0],
        [4.188790204786391, -0.3333333333333335, 0.0], [4.71238898038469, -1.8369701987210297e-16, 0.0],
        [5.235987755982988, 0.33333333333333315, 0.0], [5.759586531581287, 0.6666666666666665, 0.0],
        [6.283185307179586, 1.0, 0.0]], atol=eps_level)

    n = 3
    Vn = subcurve(V, n; close_loop=true)
    @test typeof(V) == typeof(Vn)
    @test length(Vn) == length(V) + length(V)*n

    ind = round.(Int, range(1, length(Vn), 6)) # Sample indices

    @test isapprox(Vn[ind], Point{3,Float64}[[0.0, 1.0, 0.0], [1.5707963267948966, 6.123233995736766e-17, 0.0],
        [3.141592653589793, -1.0, 0.0], [4.319689898685965, -0.2500000000000001, 0.0], [5.890486225480862, 0.75, 0.0],
        [1.5707963267948966, 1.0, 0.0]], atol=eps_level)

end

@testset "dualclad" verbose = true begin
    eps_level = 1e-6

    @testset "Triangles, single scale" begin
        F, V = tetrahedron(1.0)
        E = meshedges(F; unique_only=true)
        Fs, Fsq, Vs = dualclad(F, V, 0.5; connectivity=:face)
        @test length(Fs) == length(F)
        @test length(Fsq) == length(E)
        @test length(Vs) == length(F)*length(F[1])
        @test isapprox(Vs, Point{3,Float64}[[-0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.0, -0.15713484026367724, 0.5555555555555556], [0.0, 0.47140452079103173, -0.3333333333333333],
            [0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [-0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [0.13608276348795437, 0.07856742013183862, 0.5555555555555556],
            [0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [-0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.07856742013183862, 0.5555555555555556]], atol=eps_level)

        Fs, Fsq, Vs = dualclad(F, V, 0.5; connectivity=:edge)
        @test length(Fs) == length(F)
        @test length(Fsq) == length(F)*length(F[1])
        @test length(Vs) == length(F)*length(F[1]) + length(E)*2
        @test isapprox(Vs, Point{3,Float64}[[-0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.0, -0.15713484026367724, 0.5555555555555556],
            [0.0, 0.47140452079103173, -0.3333333333333333],
            [0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [-0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [0.13608276348795437, 0.07856742013183862, 0.5555555555555556],
            [0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [-0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.07856742013183862, 0.5555555555555556],
            [-0.4082482904638631, -0.47140452079103173, -0.3333333333333333],
            [0.4082482904638631, -0.47140452079103173, -0.3333333333333333],
            [0.20412414523193154, 0.5892556509887896, -0.3333333333333333],
            [0.6123724356957946, -0.11785113019775792, -0.3333333333333333],
            [0.0, 0.7071067811865476, 0.0], [0.0, 0.23570226039551587, 0.6666666666666667],
            [-0.20412414523193154, 0.5892556509887896, -0.3333333333333333],
            [-0.6123724356957946, -0.11785113019775792, -0.3333333333333333],
            [0.6123724356957946, -0.3535533905932738, 0.0],
            [0.20412414523193154, -0.11785113019775793, 0.6666666666666667],
            [-0.6123724356957946, -0.3535533905932738, 0.0],
            [-0.20412414523193154, -0.11785113019775793, 0.6666666666666667]], atol=eps_level)
    end

    @testset "Triangles, per face and per edge scale" begin
        F, V = tetrahedron(1.0)
        E = meshedges(F; unique_only=true)
        Fs, Fsq, Vs = dualclad(F, V, 0.5*ones(length(F)); connectivity=:face)
        @test length(Fs) == length(F)
        @test length(Fsq) == length(E)
        @test length(Vs) == length(F)*length(F[1])
        @test isapprox(Vs, Point{3,Float64}[[-0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.0, -0.15713484026367724, 0.5555555555555556], [0.0, 0.47140452079103173, -0.3333333333333333],
            [0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [-0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [0.13608276348795437, 0.07856742013183862, 0.5555555555555556],
            [0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [-0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.07856742013183862, 0.5555555555555556]], atol=eps_level)

        Fs, Fsq, Vs = dualclad(F, V, 0.5*ones(length(V)); connectivity=:edge)
        @test length(Fs) == length(F)
        @test length(Fsq) == length(F)*length(F[1])
        @test length(Vs) == length(F)*length(F[1]) + length(E)*2
        @test isapprox(Vs, Point{3,Float64}[[-0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.4082482904638631, -0.3928371006591931, -0.11111111111111109],
            [0.0, -0.15713484026367724, 0.5555555555555556],
            [0.0, 0.47140452079103173, -0.3333333333333333],
            [0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [-0.4082482904638631, -0.23570226039551587, -0.3333333333333333],
            [0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [0.13608276348795437, 0.07856742013183862, 0.5555555555555556],
            [0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.5499719409228703, -0.11111111111111109],
            [-0.5443310539518174, -0.15713484026367724, -0.11111111111111109],
            [-0.13608276348795437, 0.07856742013183862, 0.5555555555555556],
            [-0.4082482904638631, -0.47140452079103173, -0.3333333333333333],
            [0.4082482904638631, -0.47140452079103173, -0.3333333333333333],
            [0.20412414523193154, 0.5892556509887896, -0.3333333333333333],
            [0.6123724356957946, -0.11785113019775792, -0.3333333333333333],
            [0.0, 0.7071067811865476, 0.0], [0.0, 0.23570226039551587, 0.6666666666666667],
            [-0.20412414523193154, 0.5892556509887896, -0.3333333333333333],
            [-0.6123724356957946, -0.11785113019775792, -0.3333333333333333],
            [0.6123724356957946, -0.3535533905932738, 0.0],
            [0.20412414523193154, -0.11785113019775793, 0.6666666666666667],
            [-0.6123724356957946, -0.3535533905932738, 0.0],
            [-0.20412414523193154, -0.11785113019775793, 0.6666666666666667]], atol=eps_level)
    end

    @testset "Quads, single scale" begin
        F, V = cube(sqrt(3))
        E = meshedges(F; unique_only=true)
        Fs, Fsq, Vs = dualclad(F, V, 0.5; connectivity=:face)
        @test length(Fs) == length(F)
        @test length(Fsq) == length(E)
        @test length(Vs) == length(F)*length(F[1])
        @test isapprox(Vs, Point{3,Float64}[[-0.5, -0.5, -1.0], [-0.5, 0.5, -1.0], [0.5, 0.5, -1.0], [0.5, -0.5, -1.0], [0.5, -0.5, 1.0], [0.5, 0.5, 1.0], [-0.5, 0.5, 1.0], [-0.5, -0.5, 1.0], [0.5, -1.0, 0.5], [-0.5, -1.0, 0.5], [-0.5, -1.0, -0.5], [0.5, -1.0, -0.5], [-0.5, 1.0, 0.5], [0.5, 1.0, 0.5], [0.5, 1.0, -0.5], [-0.5, 1.0, -0.5], [1.0, 0.5, 0.5], [1.0, -0.5, 0.5], [1.0, -0.5, -0.5], [1.0, 0.5, -0.5], [-1.0, -0.5, 0.5], [-1.0, 0.5, 0.5], [-1.0, 0.5, -0.5], [-1.0, -0.5, -0.5]], atol=eps_level)

        Fs, Fsq, Vs = dualclad(F, V, 0.5; connectivity=:edge)
        @test length(Fs) == length(F)
        @test length(Fsq) == length(F)*length(F[1])
        @test length(Vs) == length(F)*length(F[1]) + length(E)*2
        @test isapprox(Vs, Point{3,Float64}[[-0.5, -0.5, -1.0], [-0.5, 0.5, -1.0], [0.5, 0.5, -1.0], [0.5, -0.5, -1.0], [0.5, -0.5, 1.0], [0.5, 0.5, 1.0], [-0.5, 0.5, 1.0], [-0.5, -0.5, 1.0], [0.5, -1.0, 0.5], [-0.5, -1.0, 0.5], [-0.5, -1.0, -0.5], [0.5, -1.0, -0.5], [-0.5, 1.0, 0.5], [0.5, 1.0, 0.5], [0.5, 1.0, -0.5], [-0.5, 1.0, -0.5], [1.0, 0.5, 0.5], [1.0, -0.5, 0.5], [1.0, -0.5, -0.5], [1.0, 0.5, -0.5], [-1.0, -0.5, 0.5], [-1.0, 0.5, 0.5], [-1.0, 0.5, -0.5], [-1.0, -0.5, -0.5], [-1.0, -0.5, -1.0], [-1.0, 0.5, -1.0], [1.0, -0.5, 1.0], [1.0, 0.5, 1.0], [0.5, -1.0, 1.0], [-0.5, -1.0, 1.0], [-0.5, 1.0, 1.0], [0.5, 1.0, 1.0], [-1.0, -0.5, 1.0], [-1.0, 0.5, 1.0], [-0.5, 1.0, -1.0], [0.5, 1.0, -1.0], [-1.0, -1.0, 0.5], [-1.0, -1.0, -0.5], [1.0, 1.0, 0.5], [1.0, 1.0, -0.5], [1.0, -1.0, 0.5], [1.0, -1.0, -0.5], [-1.0, 1.0, 0.5], [-1.0, 1.0, -0.5], [1.0, 0.5, -1.0], [1.0, -0.5, -1.0], [-0.5, -1.0, -1.0], [0.5, -1.0, -1.0]], atol=eps_level)
    end

    @testset "Triangles with boundary" begin
        # Cut sphere 
        F, V = geosphere(1, 1.0)
        B = [v[3]>0 for v in V]
        BF = [all(B[f]) for f in F]
        F = F[BF]
        F, V = remove_unused_vertices(F, V)
        E = meshedges(F; unique_only=true)
        Eb = boundaryedges(F)

        Fs, Fsq, Vs = dualclad(F, V, 0.5; connectivity=:face)
        ind = round.(Int, range(1, length(Vs), 6)) # Sample indices

        @test length(Fs) == length(F)
        @test length(Fsq) == length(E)
        @test length(Vs) == length(F)*length(F[1])+length(Eb)*2
        @test isapprox(Vs[ind], Point{3,Float64}[[-0.42418082864578954, -0.6741808286457895, 0.5196723314583158],
            [0.6741808286457895, 0.5196723314583158, 0.42418082864578954], [-0.28934466291663163, -0.6784693473323118, 0.6099446337878311],
            [-0.33333333333333337, 0.2936331816031539, 0.8477864643086384], [-0.1545084971874737, -0.8090169943749475, 0.5],
            [0.8194254478692206, 0.375, 0.36319552381099396]], atol=eps_level)

        Fs, Fsq, Vs = dualclad(F, V, 0.5; connectivity=:edge)
        ind = round.(Int, range(1, length(Vs), 6)) # Sample indices

        @test length(Fs) == length(F)
        @test length(Fsq) == length(F)*length(F[1])
        @test length(Vs) == length(F)*length(F[1]) + length(E)*2
        @test isapprox(Vs[ind], Point{3,Float64}[[-0.42418082864578954, -0.6741808286457895, 0.5196723314583158],
            [0.33333333333333337, 0.2936331816031539, 0.8477864643086384], [0.7852700379638512, -0.1348361657291579, 0.5368264062044048],
            [0.375, 0.23176274578121053, 0.8567627457812106], [-0.07725424859373685, -0.5965525826830871, 0.76298810626403],
            [0.8194254478692206, 0.375, 0.36319552381099396]], atol=eps_level)
    end

    @testset "Errors" begin
        # Loading a mesh
        fileName_mesh = joinpath(comododir(), "assets", "stl", "david.stl")
        M = load(fileName_mesh)

        # Obtain mesh faces and vertices
        F = tofaces(faces(M))
        V = topoints(coordinates(M))
        F, V, _ = mergevertices(F, V)

        @test_throws Exception dualclad(F, V, 0.5; connectivity=:face)
    end
end

@testset "tet2hex" verbose = true begin
    eps_level = 1e-6

    E = [Tet4{Int}(1, 2, 3, 4), Tet4{Int}(2, 3, 4, 5), Tet4{Int}(6, 7, 8, 9)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.5, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
        Point{3,Float64}(4.0, 0.0, 0.0),
        Point{3,Float64}(3.0, 1.0, 0.0),
        Point{3,Float64}(3.0, 0.5, 1.0),
    ]

    Eh, Vh = tet2hex(E, V)
    ind = round.(Int, range(1, length(Vh), 10))


    @test length(Eh) == length(E)*4
    @test isapprox(Vh[ind], Point{3,Float64}[[-1.0, 0.0, 0.0], [1.0, 1.0, 1.0], [3.0, 0.5, 1.0],
        [0.0, 0.3333333333333333, 0.0], [0.6666666666666666, 0.6666666666666666, 0.3333333333333333],
        [3.3333333333333335, 0.5, 0.3333333333333333], [-0.5, 0.5, 0.0], [1.0, 0.5, 0.5],
        [3.5, 0.5, 0.0], [3.0, 0.75, 0.5]], atol=eps_level)

    @test isa(Eh, Vector{Hex8{Int}})
    @test isa(Vh, Vector{eltype(V)})

end

@testset "element2faces" verbose = true begin
    @testset "hex8" begin
        boxDim = [1.0, 2.0, 3.0] # Dimensions for the box in each direction
        boxEl = [1, 1, 1] # Number of elements to use in each direction 
        E, V, F, Fb, CFb_type = hexbox(boxDim, boxEl)
        F = element2faces(E)
        @test length(F) == length(E)*6
        @test isa(F, Vector{QuadFace{Int}})
        @test F[1] == [3, 4, 2, 1]

        boxDim = [1.0, 2.0, 3.0] # Dimensions for the box in each direction
        boxEl = [1, 2, 3] # Number of elements to use in each direction 
        E, V, F, Fb, CFb_type = hexbox(boxDim, boxEl)
        F = element2faces(E)
        @test length(F) == length(E)*6
        @test isa(F, Vector{QuadFace{Int}})
        @test F[1] == [3, 4, 2, 1]
    end

    @testset "hex20" begin
        E8 = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8)]
        V8 = [Point{3,Float64}(-1.0, -1.0, 0.0),
            Point{3,Float64}(-1.0, 1.0, 0.0),
            Point{3,Float64}(1.0, 1.0, 0.0),
            Point{3,Float64}(1.0, -1.0, 0.0),
            Point{3,Float64}(-1.0, -1.0, 1.0),
            Point{3,Float64}(-1.0, 1.0, 1.0),
            Point{3,Float64}(1.0, 1.0, 1.0),
            Point{3,Float64}(1.0, -1.0, 1.0),
        ]
        E, V = hex8_hex20(E8, V8)
        F = element2faces(E)
        @test length(F) == length(E)*6
        @test isa(F, Vector{NgonFace{8,Int}})
        @test F[1] == NgonFace{8,Int64}(4, 11, 3, 10, 2, 9, 1, 12)
    end

    @testset "hex27" begin
        E8 = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8)]
        V8 = [Point{3,Float64}(-1.0, -1.0, 0.0),
            Point{3,Float64}(-1.0, 1.0, 0.0),
            Point{3,Float64}(1.0, 1.0, 0.0),
            Point{3,Float64}(1.0, -1.0, 0.0),
            Point{3,Float64}(-1.0, -1.0, 1.0),
            Point{3,Float64}(-1.0, 1.0, 1.0),
            Point{3,Float64}(1.0, 1.0, 1.0),
            Point{3,Float64}(1.0, -1.0, 1.0),
        ]
        E, V = hex8_hex27(E8, V8)
        F = element2faces(E)
        @test length(F) == length(E)*6
        @test isa(F, Vector{NgonFace{8,Int}})
        @test F[1] == NgonFace{8,Int64}(4, 11, 3, 10, 2, 9, 1, 12)
    end

    @testset "tet4" begin
        E = [Tet4{Int}(1, 2, 3, 4)]
        F = element2faces(E)
        @test length(F) == length(E)*4
        @test isa(F, Vector{TriangleFace{Int}})
        @test F[1] == [3, 2, 1]

        E = [Tet4{Int}(1, 2, 3, 4), Tet4{Int}(2, 3, 4, 5), Tet4{Int}(6, 7, 8, 9)]
        F = element2faces(E)
        @test length(F) == length(E)*4
        @test isa(F, Vector{TriangleFace{Int}})
        @test F[1] == [3, 2, 1]
    end

    @testset "penta6" begin
        E = [Penta6{Int}(1, 2, 3, 4, 5, 6)]
        F = element2faces(E)
        @test isa(F, Tuple)
        @test length(F[1]) == length(E)*2
        @test length(F[2]) == length(E)*3
        @test isa(F[1], Vector{TriangleFace{Int}})
        @test isa(F[2], Vector{QuadFace{Int}})
        @test F[1][1] == [3, 2, 1]

        E = [Penta6{Int}(1, 2, 3, 4, 5, 6), Penta6{Int}(1, 2, 3, 7, 8, 9), Penta6{Int}(7, 8, 9, 4, 5, 6)]
        F = element2faces(E)
        @test isa(F, Tuple)
        @test length(F[1]) == length(E)*2
        @test length(F[2]) == length(E)*3
        @test isa(F[1], Vector{TriangleFace{Int}})
        @test isa(F[2], Vector{QuadFace{Int}})
        @test F[1][1] == [3, 2, 1]
    end

    @testset "penta15" begin
        E = [Penta15{Int}(collect(1:15))]
        F = element2faces(E)
        @test isa(F, Tuple)
        @test length(F[1]) == length(E)*2
        @test length(F[2]) == length(E)*3
        @test isa(F[1], Vector{NgonFace{6,Int}})
        @test isa(F[2], Vector{NgonFace{8,Int}})
        @test F[1][1] == NgonFace{6,Int64}(3, 8, 2, 7, 1, 9)

        E = [Penta15{Int}(collect(1:15)), Penta15{Int}(collect(16:30)), Penta15{Int}(collect(31:45))]
        F = element2faces(E)
        @test isa(F, Tuple)
        @test length(F[1]) == length(E)*2
        @test length(F[2]) == length(E)*3
        @test isa(F[1], Vector{NgonFace{6,Int}})
        @test isa(F[2], Vector{NgonFace{8,Int}})
        @test F[1][1] == NgonFace{6,Int64}(3, 8, 2, 7, 1, 9)
    end

    @testset "Rhombicdodeca14" begin
        nf = 12
        E = [Rhombicdodeca14{Int}(1:14)]
        F = element2faces(E)
        @test length(F) == length(E)*nf
        @test isa(F, Vector{QuadFace{Int}})
        @test F[1] == [1, 10, 5, 9]

        E = [Rhombicdodeca14{Int}(1:14), Rhombicdodeca14{Int}(8:21), Rhombicdodeca14{Int}(22:35)]
        F = element2faces(E)
        @test length(F) == length(E)*nf
        @test isa(F, Vector{QuadFace{Int}})
        @test F[1] == [1, 10, 5, 9]
        @test F[nf+1] == [8, 17, 12, 16]
    end

    @testset "Truncatedocta24" begin
        E = [Truncatedocta24{Int}(1:24)]
        F = element2faces(E)
        @test isa(F, Tuple)
        @test length(F[1]) == length(E)*8
        @test length(F[2]) == length(E)*6
        @test isa(F[1], Vector{NgonFace{6,Int64}})
        @test isa(F[2], Vector{QuadFace{Int}})
        @test F[1][1] == [6, 18, 1, 13, 3, 15]
        @test F[2][1] == [2, 3, 13, 16]

        E = [Truncatedocta24{Int}(i:(i+23)) for i=1:4]
        F = element2faces(E)
        @test isa(F, Tuple)
        @test length(F[1]) == length(E)*8
        @test length(F[2]) == length(E)*6
        @test isa(F[1], Vector{NgonFace{6,Int64}})
        @test isa(F[2], Vector{QuadFace{Int}})
        @test F[1][1] == [6, 18, 1, 13, 3, 15]
        @test F[2][1] == [2, 3, 13, 16]
    end

    @testset "Tet10" begin
        E = [Tet10{Int}(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)]
        F = element2faces(E)
        @test length(F) == length(E)*4
        @test isa(F, Vector{NgonFace{6,Int}})
        @test F[1] == [3, 6, 2, 5, 1, 7]

        E = [Tet10{Int}(collect(1:10)), Tet10{Int}(collect(11:20))]
        F = element2faces(E)
        @test length(F) == length(E)*4
        @test isa(F, Vector{NgonFace{6,Int}})
        @test F[1] == [3, 6, 2, 5, 1, 7]
    end

    @testset "Tet15" begin
        E = [Tet15{Int}(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)]
        F = element2faces(E)
        @test length(F) == length(E)*4
        @test isa(F, Vector{NgonFace{6,Int}})
        @test F[1] == [3, 6, 2, 5, 1, 7]

        E = [Tet15{Int}(collect(1:15)), Tet15{Int}(collect(16:30))]
        F = element2faces(E)
        @test length(F) == length(E)*4
        @test isa(F, Vector{NgonFace{6,Int}})
        @test F[1] == [3, 6, 2, 5, 1, 7]
    end

    @testset "errors" begin
        F = [QuadFace(collect(1:4))]
        @test_throws Exception element2faces(F)
    end
end

@testset "subhex" verbose = true begin
    boxDim = [1.0, 2.0, 3.0] # Dimensions for the box in each direction
    boxEl = [1, 1, 1] # Number of elements to use in each direction 
    E, V, F, Fb, CFb_type = hexbox(boxDim, boxEl)

    Eh0, Vh0 = subhex(E, V, 1; direction=0)
    Eh1, Vh1 = subhex(E, V, 1; direction=1)
    Eh2, Vh2 = subhex(E, V, 1; direction=2)
    Eh3, Vh3 = subhex(E, V, 1; direction=3)

    @test length(Eh0) == length(E)*8
    @test length(Eh1) == length(E)*2
    @test length(Eh2) == length(E)*2
    @test length(Eh3) == length(E)*2

    @test length(Vh0) == 27
    @test length(Vh1) == 12
    @test length(Vh2) == 12
    @test length(Vh3) == 12

    @test isa(Vh0, Vector{eltype(V)})

    Eh0, Vh0 = subhex(E, V, 2; direction=0)
    @test length(Eh0) == length(E)*8*8
    @test isa(Eh0, Vector{Hex8{Int}})
    @test isa(Vh0, Vector{eltype(V)})

    # Check when n=0 (no refinement)
    Eh0, Vh0 = subhex(E, V, 0; direction=0)
    @test Eh0 == E
    @test Vh0 == V

    @test_throws Exception subhex(E, V, -1; direction=0)
end

@testset "subpenta" verbose = true begin
    r = 1.0 # Radius
    n = 0
    t = 1.0
    nSteps = 2
    direction=:positive
    Fs, Vs = tridisc(r, n)
    E, V = extrudefaces(Fs, Vs; extent=t, direction=direction, num_steps=nSteps)

    Eh0, Vh0 = subpenta(E, V, 1; direction=0)
    Eh1, Vh1 = subpenta(E, V, 1; direction=1)
    Eh2, Vh2 = subpenta(E, V, 1; direction=2)

    @test length(Eh0) == length(E)*8
    @test length(Eh1) == length(E)*4
    @test length(Eh2) == length(E)*2

    @test length(Vh0) == 57
    @test length(Vh1) == 38
    @test length(Vh2) == 21

    @test isa(Vh0, Vector{eltype(V)})

    Eh0, Vh0 = subpenta(E, V, 2; direction=0)
    @test length(Eh0) == length(E)*8^2
    @test isa(Eh0, Vector{Penta6{Int}})
    @test isa(Vh0, Vector{eltype(V)})

    # Check when n=0 (no refinement)
    Eh0, Vh0 = subpenta(E, V, 0; direction=0)
    @test Eh0 == E
    @test Vh0 == V

    @test_throws Exception subpenta(E, V, -1; direction=0)
end

@testset "rhombicdodecahedron" verbose = true begin
    eps_level = 1e-6
    F, V = rhombicdodecahedron(1.0)
    @test isa(F, Vector{QuadFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == 12
    @test isapprox(V[1], [0.0, -0.5, -sqrt(2)/4], atol=eps_level)

    Vt = deepcopy(V)
    w = π
    F, V = rhombicdodecahedron(w)
    @test isapprox(V, Vt .* w, atol=eps_level)
end

@testset "tri2quad" verbose = true begin
    eps_level = 1e-6

    @testset "tri2quad, split" verbose = true begin
        @testset "Single triangle" begin
            F = [TriangleFace{Int}(1, 2, 3)]
            V = [Point{3,Float64}(0.0, 0.0, 0.0), Point{3,Float64}(1.0, 0.0, 0.0), Point{3,Float64}(1.0, 1.0, 0.0)]

            E = meshedges(F; unique_only=true)
            Fq, Vq = tri2quad(F, V; method=:split)
            @test length(Fq) == length(F)*3
            @test length(Vq) == length(V)+length(F)+length(E)
            @test isa(Fq, Vector{QuadFace{Int}})
            @test isa(Vq, typeof(V))
            @test isapprox(Vq, Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0],
                [0.6666666666666666, 0.3333333333333333, 0.0], [0.5, 0.0, 0.0], [1.0, 0.5, 0.0],
                [0.5, 0.5, 0.0]], atol=eps_level)
        end

        @testset "4 triangle tetrahedron mesh" begin
            r = 1.0 #radius
            F, V = platonicsolid(1, r)

            E = meshedges(F; unique_only=true)
            Fq, Vq = tri2quad(F, V; method=:split)

            ind = round.(Int, range(1, length(Vq), 6))

            @test length(Fq) == length(F)*3
            @test length(Vq) == length(V)+length(F)+length(E)
            @test isa(Fq, Vector{QuadFace{Int}})
            @test isa(Vq, typeof(V))
            @test isapprox(Vq[ind], Point{3,Float64}[[-0.8164965809277261, -0.47140452079103173, -0.3333333333333333],
                [0.0, 0.9428090415820635, -0.3333333333333333], [0.0, 0.0, -0.3333333333333333],
                [0.0, -0.47140452079103173, -0.3333333333333333], [0.0, 0.47140452079103173, 0.33333333333333337],
                [-0.4082482904638631, -0.23570226039551587, 0.33333333333333337]], atol=eps_level)
        end

        @testset "icosahedron" begin
            r = 1.0 #radius
            F, V = platonicsolid(4, r)

            E = meshedges(F; unique_only=true)
            Fq, Vq = tri2quad(F, V; method=:split)

            ind = round.(Int, range(1, length(Vq), 6))

            @test length(Fq) == length(F)*3
            @test length(Vq) == length(V)+length(F)+length(E)
            @test isa(Fq, Vector{QuadFace{Int}})
            @test isa(Vq, typeof(V))
            @test isapprox(Vq[ind], Point{3,Float64}[[0.0, -0.5257311121191336, -0.85065080835204],
                [-0.28355026945068, 0.0, -0.7423442429410713], [0.4587939734903912, -0.4587939734903912, 0.4587939734903912],
                [-0.2628655560595668, -0.6881909602355868, 0.42532540417602], [-0.6881909602355868, -0.42532540417602, -0.2628655560595668],
                [-0.6881909602355868, -0.42532540417602, 0.2628655560595668]], atol=eps_level)
        end
    end

    @testset "tri2quad, rhombic" verbose = true begin
        @testset "Single triangle" begin
            F = [TriangleFace{Int}(1, 2, 3)]
            V = [Point{3,Float64}(0.0, 0.0, 0.0), Point{3,Float64}(1.0, 0.0, 0.0), Point{3,Float64}(1.0, 1.0, 0.0)]

            E = meshedges(F; unique_only=true)
            Fq, Vq = tri2quad(F, V; method=:rhombic)
            @test isempty(Fq)
            @test length(Vq) == length(V)+length(F)
            @test isa(Fq, Vector{QuadFace{Int}})
            @test isa(Vq, typeof(V))
            @test isapprox(Vq, Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]], atol=eps_level)
        end

        @testset "Single triangle, refined once" begin
            F = [TriangleFace{Int}(1, 2, 3)]
            V = [Point{3,Float64}(0.0, 0.0, 0.0), Point{3,Float64}(1.0, 0.0, 0.0), Point{3,Float64}(1.0, 1.0, 0.0)]
            F, V = subtri(F, V, 1)

            E = meshedges(F; unique_only=true)
            Fq, Vq = tri2quad(F, V; method=:rhombic)
            @test length(Fq) == 3
            @test length(Vq) == length(V)+length(F)
            @test isa(Fq, Vector{QuadFace{Int}})
            @test isa(Vq, typeof(V))
            @test isapprox(Vq, Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.5, 0.0], [0.5, 0.5, 0.0],
                [0.6666666666666666, 0.3333333333333333, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0]], atol=eps_level)
        end

        @testset "4 triangle tetrahedron mesh" begin
            r = 1.0 #radius
            F, V = platonicsolid(1, r)

            E = meshedges(F; unique_only=true)
            Fq, Vq = tri2quad(F, V; method=:rhombic)

            ind = round.(Int, range(1, length(Vq), 6))

            @test length(Fq) == length(E)
            @test length(Vq) == length(V)+length(F)
            @test isa(Fq, Vector{QuadFace{Int}})
            @test isa(Vq, typeof(V))
            @test isapprox(Vq, Point{3,Float64}[[-0.8164965809277261, -0.47140452079103173, -0.3333333333333333],
                [0.8164965809277261, -0.47140452079103173, -0.3333333333333333],
                [0.0, 0.0, 1.0], [0.0, 0.9428090415820635, -0.3333333333333333],
                [0.0, -0.3142696805273545, 0.11111111111111112], [0.0, 0.0, -0.3333333333333333],
                [0.27216552697590873, 0.15713484026367724, 0.11111111111111115],
                [-0.27216552697590873, 0.15713484026367724, 0.11111111111111112]], atol=eps_level)
        end

        @testset "icosahedron" begin
            r = 1.0 #radius
            F, V = platonicsolid(4, r)

            E = meshedges(F; unique_only=true)
            Fq, Vq = tri2quad(F, V; method=:rhombic)

            ind = round.(Int, range(1, length(Vq), 6))

            @test length(Fq) == length(E)
            @test length(Vq) == length(V)+length(F)
            @test isa(Fq, Vector{QuadFace{Int}})
            @test isa(Vq, typeof(V))
            @test isapprox(Vq[ind], Point{3,Float64}[[0.0, -0.5257311121191336, -0.85065080835204],
                [0.5257311121191336, 0.85065080835204, 0.0], [-0.28355026945068, 0.0, -0.7423442429410713],
                [-0.4587939734903912, 0.4587939734903912, 0.4587939734903912], [0.28355026945068, 0.0, 0.7423442429410713],
                [-0.4587939734903912, 0.4587939734903912, -0.4587939734903912]], atol=eps_level)
        end
    end
end

@testset "tetgenmesh" verbose = true begin
    eps_level = 1e-4

    @testset "One region sphere" begin
        r = pi/2
        F1, V1 = geosphere(3, r)
        E, V, CE, Fb, Cb = tetgenmesh(F1, V1)
        vol = sum(tetvolume(E, V))
        vol_true = surfacevolume(F1, V1)

        @test isa(E, Vector{Tet4{eltype(F1[1])}})
        @test isa(V, typeof(V1))
        @test length(Fb) == length(F1)
        @test isapprox(vol, vol_true, atol=eps_level)

        # Create 32-bit types to check type inheritance
        F1, V1 = geosphere(3, 1)
        F1 = [TriangleFace{Int32}(f) for f in F1]
        V1 = [Point{3,Float32}(v) for v in V1]
        E, V, CE, Fb, Cb = tetgenmesh(F1, V1)

        @test isa(E, Vector{Tet4{eltype(F1[1])}})
        @test isa(V, typeof(V1))
    end

    @testset "One region sphere Tet10" begin
        r = pi/2
        F1, V1 = geosphere(3, r)
        element_type = Tet10{Int}
        E, V, CE, Fb, Cb = tetgenmesh(F1, V1; element_type=element_type)

        @test isa(E, Vector{Tet10{eltype(F1[1])}})
        @test isa(V, typeof(V1))
        @test length(Fb) == length(F1)
    end

    @testset "Two region sphere" begin
        r1 = 2.0
        r2 = r1/2
        F1, V1 = geosphere(3, r1)
        D1 = edgelengths(F1, V1)

        F2, V2 = geosphere(3, r2)
        D2 = edgelengths(F2, V2)
        vol_true = abs(surfacevolume(F1, V1))

        F2 = [f .+ length(V1) for f in invert_faces(F2)]
        Fb = [F1; F2]
        Vb = [V1; V2]

        vol1 = mean(D1)^3 / (6.0*sqrt(2.0))
        vol2 = mean(D2)^3 / (6.0*sqrt(2.0))

        Cb = ones(length(Fb))
        Cb[(length(F1)+1):end] .+= 1

        v_region1 = Point{3,Float64}(r2+((r1-r2)/2), 0.0, 0.0)
        v_region2 = Point{3,Float64}(0.0, 0.0, 0.0)

        region_vol = [vol1, vol2]

        stringOpt = "paAqYQ"
        E, V, CE, Fb, Cb = tetgenmesh(Fb, Vb; facetmarkerlist=Cb, V_regions=[v_region1, v_region2], region_vol=region_vol, stringOpt)
        vol = sum(tetvolume(E, V))

        @test isa(E, Vector{Tet4{eltype(F1[1])}})
        @test isa(V, typeof(Vb))
        @test length(Fb) == length(F1)+length(F2)
        @test isapprox(vol, vol_true, atol=eps_level)

        r1 = 2.0
        r2 = r1/2
        F1, V1 = geosphere(3, r1)
        D1 = edgelengths(F1, V1)

        F2, V2 = geosphere(3, r2)
        D2 = edgelengths(F2, V2)
        vol_true = abs(surfacevolume(F1, V1))

        F2 = [f .+ length(V1) for f in invert_faces(F2)]
        Fb = [F1; F2]
        Vb = [V1; V2]

        vol1 = mean(D1)^3 / (6.0*sqrt(2.0))
        vol2 = mean(D2)^3 / (6.0*sqrt(2.0))

        Cb = ones(length(Fb))
        Cb[(length(F1)+1):end] .+= 1

        v_region1 = Point{3,Float64}(r2+((r1-r2)/2), 0.0, 0.0)
        v_region2 = Point{3,Float64}(0.0, 0.0, 0.0)

        region_vol = [vol1, vol2]

        stringOpt = "paAqYQ"
        E, V, CE, Fb, Cb = tetgenmesh(Fb, Vb; facetmarkerlist=Cb, V_regions=[v_region1, v_region2], region_vol=vol1, stringOpt)
        vol = sum(tetvolume(E, V))

        @test isa(E, Vector{Tet4{eltype(F1[1])}})
        @test isa(V, typeof(Vb))
        @test length(Fb) == length(F1)+length(F2)
        @test isapprox(vol, vol_true, atol=eps_level)

        # Check errror
        @test_throws Exception tetgenmesh(Fb, Vb; facetmarkerlist=Cb, V_regions=[v_region1, v_region2], region_vol=[1, 2, 3, 4], stringOpt)
        @test_throws Exception tetgenmesh(Fb, Vb; facetmarkerlist=[1, 2], V_regions=[v_region1, v_region2], region_vol=region_vol, stringOpt)

    end

    @testset "Sphere with hole" begin
        r1 = 2.0
        r2 = r1/2

        F1, V1 = geosphere(3, r1)
        F2, V2 = geosphere(2, r2)
        vol_true = abs(surfacevolume(F1, V1))-abs(surfacevolume(F2, V2))

        F2 = [f .+ length(V1) for f in invert_faces(F2)]
        Fb = [F1; F2]
        Vb = [V1; V2]

        D = edgelengths(Fb, Vb)
        vol1 = mean(D)^3 / (6.0*sqrt(2.0))

        Cb = ones(length(Fb))
        Cb[(length(F1)+1):end] .+= 1

        v_hole = Point{3,Float64}(0.0, 0.0, 0.0)
        v_region = Point{3,Float64}(r2+((r1-r2)/2), 0.0, 0.0)

        stringOpt = "paAqYQ"
        E, V, CE, Fb, Cb = tetgenmesh(Fb, Vb; facetmarkerlist=Cb, V_regions=[v_region], region_vol=vol1, V_holes=[v_hole], stringOpt)
        vol = sum(tetvolume(E, V))

        @test isa(E, Vector{Tet4{eltype(F1[1])}})
        @test isa(V, typeof(Vb))
        @test length(Fb) == length(F1)+length(F2)
        @test isapprox(vol, vol_true, atol=eps_level)
    end

end

@testset "surfacevolume" verbose = true begin
    @testset "Sphere triangulation" begin
        eps_level = 0.1 # high due to mesh approximation
        r = 2.5
        n = 5
        F, V = geosphere(n, r)
        vol = surfacevolume(F, V)
        volTheoretical = 4/3*pi*r^3
        @test isapprox(vol, volTheoretical, atol=eps_level)
    end
    @testset "Box quadrangulation" begin
        eps_level = 1e-6
        boxDim = [2.0, 3.0, 4.0]
        boxEl = [2, 3, 4]
        F, V = quadbox(boxDim, boxEl)
        vol = surfacevolume(F, V)
        volTheoretical = prod(boxDim)
        @test isapprox(vol, volTheoretical, atol=eps_level)
    end
end

@testset "tetvolume" verbose = true begin
    @testset "Sphere" begin
        eps_level = 0.1 # high due to mesh approximation     
        r = 1.0
        F1, V1 = geosphere(3, r)
        E, V, CE, Fb, Cb = tetgenmesh(F1, V1)
        volTheoretical = 4/3*pi*r^3
        volVec = tetvolume(E, V)
        vol = sum(volVec)
        @test isapprox(vol, volTheoretical, atol=eps_level)
    end

    @testset "Box" begin
        eps_level = 1e-6
        boxDim = [2.0, 3.0, 4.0] # Dimensions for the box in each direction
        pointSpacing = 0.5
        E, V, Fb, Cb = tetbox(boxDim, pointSpacing)
        volTheoretical = prod(boxDim)
        volVec = tetvolume(E, V)
        vol = sum(volVec)
        @test isapprox(vol, volTheoretical, atol=eps_level)
    end
end

@testset "hexvolume" verbose = true begin
    @testset "Sphere" begin
        eps_level = 0.1 # high due to mesh approximation     
        r = 2.5
        pointSpacing = 0.1
        E, V = hexsphere(r, pointSpacing)
        volTheoretical = 4/3*pi*r^3
        volVec = hexvolume(E, V)
        vol = sum(volVec)
        @test isapprox(vol, volTheoretical, atol=eps_level)
    end

    @testset "Box" begin
        eps_level = 1e-6
        boxDim = [2.0, 3.0, 4.0] # Dimensions for the box in each direction
        pointSpacing = 0.5
        boxEl = ceil.(Int, boxDim ./ pointSpacing) # Number of elements to use in each direction 
        E, V, F, Fb, CFb_type = hexbox(boxDim, boxEl)
        volTheoretical = prod(boxDim)
        volVec = hexvolume(E, V)
        vol = sum(volVec)
        @test isapprox(vol, volTheoretical, atol=eps_level)
    end
end

@testset "extrudefaces" verbose = true begin
    eps_level = 1e-6

    @testset "Single QuadFace" begin
        F = QuadFace{Int}(1, 2, 3, 4)
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]
        d = 2.0
        num_steps = 4
        directionSet = (:positive, :negative, :both)
        for direction in directionSet
            E, VE = extrudefaces(F, V; extent=d, direction=direction, num_steps=num_steps)
            E_ind = reduce(vcat, E)
            @test isa(E, Vector{Hex8{Int}})
            @test isa(VE, Vector{eltype(V)})
            @test length(VE) == num_steps * length(V)
            @test length(E) == (num_steps-1)
            @test minimum(E_ind) == 1
            @test maximum(E_ind) == length(VE)
            @test E == Hex8{Int}[[1, 2, 3, 4, 5, 6, 7, 8], [5, 6, 7, 8, 9, 10, 11, 12], [9, 10, 11, 12, 13, 14, 15, 16]]
        end
        ind = round.(Int, range(1, length(VE), 6))
        E, VE = extrudefaces(F, V; extent=d, direction=:positive, num_steps=num_steps)
        @test isapprox(VE[ind], Point{3,Float64}[[0.0, 0.0, 0.0], [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.6666666666666666], [1.0, 0.0, 1.3333333333333333],
            [0.0, 0.0, 2.0], [0.0, 1.0, 2.0]], atol=eps_level)
    end

    @testset "Vector with single QuadFace" begin
        F = QuadFace{Int}[[1, 2, 3, 4]]
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]

        d = 2.0
        num_steps = 4
        directionSet = (:positive, :negative, :both)
        for direction in directionSet
            E, VE = extrudefaces(F, V; extent=d, direction=direction, num_steps=num_steps)
            E_ind = reduce(vcat, E)
            @test isa(E, Vector{Hex8{Int}})
            @test isa(VE, Vector{eltype(V)})
            @test length(VE) == num_steps * length(V)
            @test length(E) == (num_steps-1) * length(F)
            @test minimum(E_ind) == 1
            @test maximum(E_ind) == length(VE)
            @test E == Hex8{Int}[[1, 2, 3, 4, 5, 6, 7, 8], [5, 6, 7, 8, 9, 10, 11, 12], [9, 10, 11, 12, 13, 14, 15, 16]]
        end
        ind = round.(Int, range(1, length(VE), 6))
        E, VE = extrudefaces(F, V; extent=d, direction=:positive, num_steps=num_steps)
        @test isapprox(VE[ind], Point{3,Float64}[[0.0, 0.0, 0.0], [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.6666666666666666], [1.0, 0.0, 1.3333333333333333],
            [0.0, 0.0, 2.0], [0.0, 1.0, 2.0]], atol=eps_level)
    end

    @testset "Vector of QuadFaces" begin
        F = QuadFace{Int}[[1, 2, 3, 4], [5, 6, 3, 2]]
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0]]

        d = 2.0
        num_steps = 4
        directionSet = (:positive, :negative, :both)
        for direction in directionSet
            E, VE = extrudefaces(F, V; extent=d, direction=direction, num_steps=num_steps)
            E_ind = reduce(vcat, E)
            @test isa(E, Vector{Hex8{Int}})
            @test isa(VE, Vector{eltype(V)})
            @test length(VE) == num_steps * length(V)
            @test length(E) == (num_steps-1) * length(F)
            @test minimum(E_ind) == 1
            @test maximum(E_ind) == length(VE)
            @test E == Hex8{Int}[[1, 2, 3, 4, 7, 8, 9, 10], [5, 6, 3, 2, 11, 12, 9, 8],
                [7, 8, 9, 10, 13, 14, 15, 16], [11, 12, 9, 8, 17, 18, 15, 14],
                [13, 14, 15, 16, 19, 20, 21, 22], [17, 18, 15, 14, 23, 24, 21, 20]]
        end
        ind = round.(Int, range(1, length(VE), 6))
        E, VE = extrudefaces(F, V; extent=d, direction=:positive, num_steps=num_steps)
        @test isapprox(VE[ind], Point{3,Float64}[[0.0, 0.0, 0.0], [2.0, 1.0, 0.0],
            [0.0, 1.0, 0.6666666666666666], [1.0, 1.0, 1.3333333333333333],
            [0.0, 0.0, 2.0], [2.0, 1.0, 2.0]], atol=eps_level)
    end

    @testset "Vector with single TriangleFace" begin
        T = Int64
        F = TriangleFace{T}[[1, 2, 3]]
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]

        d = 2.0
        num_steps = 4
        directionSet = (:positive, :negative, :both)
        for direction in directionSet
            E, VE = extrudefaces(F, V; extent=d, direction=direction, num_steps=num_steps)
            E_ind = reduce(vcat, E)
            @test isa(E, Vector{Penta6{T}})
            @test isa(VE, Vector{eltype(V)})
            @test length(VE) == num_steps * length(V)
            @test length(E) == (num_steps-1) * length(F)
            @test minimum(E_ind) == 1
            @test maximum(E_ind) == length(VE)
            @test E == Penta6{Int32}[[1, 2, 3, 4, 5, 6], [4, 5, 6, 7, 8, 9], [7, 8, 9, 10, 11, 12]]
        end
        E, VE = extrudefaces(F, V; extent=d, direction=:positive, num_steps=num_steps)
        ind = round.(T, range(1, length(VE), 6))
        @test isapprox(VE[ind], Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0],
            [1.0, 0.0, 0.6666666666666666], [1.0, 0.0, 1.3333333333333333],
            [0.0, 0.0, 2.0], [1.0, 1.0, 2.0]], atol=eps_level)
    end

    @testset "Vector of TriangleFaces" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 4, 3]]
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]]

        d = 2.0
        num_steps = 4
        directionSet = (:positive, :negative, :both)
        for direction in directionSet
            E, VE = extrudefaces(F, V; extent=d, direction=direction, num_steps=num_steps)
            E_ind = reduce(vcat, E)
            @test isa(E, Vector{Penta6{Int}})
            @test isa(VE, Vector{eltype(V)})
            @test length(VE) == num_steps * length(V)
            @test length(E) == (num_steps-1) * length(F)
            @test minimum(E_ind) == 1
            @test maximum(E_ind) == length(VE)
            @test E == Penta6{Int}[[1, 2, 3, 5, 6, 7], [2, 4, 3, 6, 8, 7],
                [5, 6, 7, 9, 10, 11], [6, 8, 7, 10, 12, 11], [9, 10, 11, 13, 14, 15],
                [10, 12, 11, 14, 16, 15]]
        end
        ind = round.(Int, range(1, length(VE), 6))
        E, VE = extrudefaces(F, V; extent=d, direction=:positive, num_steps=num_steps)
        @test isapprox(VE[ind], Point{3,Float64}[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0],
            [1.0, 1.0, 0.6666666666666666], [1.0, 0.0, 1.3333333333333333],
            [0.0, 0.0, 2.0], [2.0, 0.0, 2.0]], atol=eps_level)
    end

    @testset "errors" begin
        F = TriangleFace{Int}[[1, 2, 3], [2, 4, 3]]
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]]

        d = 2.0
        num_steps = 4
        direction = :wrong
        @test_throws Exception extrudefaces(F, V; extent=d, direction=direction, num_steps=num_steps)

        d = 2.0
        num_steps = -5
        direction = :wrong
        @test_throws Exception extrudefaces(F, V; extent=d, direction=direction, num_steps=num_steps)

        d = 2.0
        num_steps = 5
        F = LineFace{Int}[[1, 2], [3, 4]]
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]]
        @test_throws Exception extrudefaces(F, V; extent=d, direction=:positive, num_steps=num_steps)
    end
end

@testset "filletcurve" verbose = true begin
    eps_level = 1e-6

    @testset "Two point line" begin
        V = Point{3,Float64}[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]
        close_loop = false
        VC = filletcurve(V; rMax=nothing, constrain_method=:max, n=25, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test VC == V # Unchanged input 
    end

    @testset "Three points 90 degree lines" begin
        # Forms quarter of a circle when rMax=nothing
        d = 10.0 # This should become radius of circle segment 
        V = Point{3,Float32}[[d, 0.0, 0.0], [d, d, 0.0], [0.0, d, 0.0]]
        close_loop = false
        n = 25
        r = nothing
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == n # Number equals n since this should be a full round
        @test all(isapprox.(norm.(VC), d, atol=eps_level))

        VC = filletcurve(V; rMax=0.0, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test VC == V # Unchanged input 

        VC = filletcurve(V; rMax=d, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == n # Number equals n since this should be a full round
        @test all(isapprox.(norm.(VC), d, atol=eps_level))
    end

    @testset "5 points straight (no round) then 90 degree" begin
        # Forms quarter of a circle when rMax=nothing
        d = 10.0 # This should become radius of circle segment 
        V = Point{3,Float32}[[0.0, 0.0, 0.0], [d, 0.0, 0.0], [2*d, 0.0, 0.0], [2*d, d, 0.0], [3*d, d, 0.0]]
        close_loop = false
        n = 25
        r = d/3
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == length(V)+2*n-2

        VC = filletcurve(V; rMax=0.0, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test VC == V # Unchanged input 
    end

    @testset "Zero radius requested" begin
        # Forms quarter of a circle when rMax=nothing
        d = 10.0 # This should become radius of circle segment 
        V = Point{3,Float32}[[d, 0.0, 0.0], [d, d, 0.0], [0.0, d, 0.0]]
        close_loop = false
        n = 25
        r = 0.0
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test VC == V # Unchanged input 
    end

    @testset "4-corners of square non-closed" begin
        # Keeps start and end but forms half circle with radius d (when rMax=nothing) in place of 2 other corners. 
        d = 10.0
        V = Point{3,Float64}[[-d, -d, 0.0], [d, -d, 0.0], [d, d, 0.0], [-d, d, 0.0]]
        close_loop = false
        n = 25
        r = nothing
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == length(V)-2+2*n-1
        @test VC[1] == VC[1]
        @test VC[end] == VC[end]
        @test all(isapprox.(norm.(VC[2:(end-1)]), d, atol=eps_level))
    end

    @testset "4-corners of square closed" begin
        d = 10.0
        V = Point{3,Float64}[[-d, -d, 0.0], [d, -d, 0.0], [d, d, 0.0], [-d, d, 0.0]]
        close_loop = true
        n = 5

        # Forms circle with radius d
        r = nothing
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == (n*length(V))-length(V)
        @test all(isapprox.(norm.(VC), d, atol=eps_level))

        # Forms rounded square with n points for each round 
        r = d/2.0
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == (n*length(V))
        @test isapprox(minimum(norm.(VC)), sqrt(d^2+(d-r)^2), atol=eps_level)
    end

    @testset "Varying radius" begin
        d = 10.0
        V = Point{3,Float64}[[-d, -d, 0.0], [d, -d, 0.0], [d, d, 0.0], [-d, d, 0.0]]
        close_loop = true
        n = 5
        r = [2.0, 3.0, 0.0, 4.5] # With 1-zero entry we also test not rounding a point
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == (n*length(V))-n+1
        @test isapprox(minimum(norm.(VC)), sqrt(d^2+(d-maximum(r))^2), atol=eps_level)
    end

    @testset "Circular polygon" begin
        # Forms circle 
        d = 10.0
        nc = 12
        V = circlepoints(d, nc)
        close_loop = true
        n = 15
        r = nothing
        VC = filletcurve(V; rMax=r, constrain_method=:max, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == (n*length(V))-length(V)
        @test all(isapprox.(norm.(VC), d*cos(π/nc), atol=eps_level))

        VC = filletcurve(V; rMax=r, constrain_method=:mid, n=n, close_loop=close_loop, eps_level=1e-6)
        @test eltype(VC) == eltype(V) # Same type
        @test length(VC) == (n*length(V))-length(V)
        @test all(isapprox.(norm.(VC), d*cos(π/nc), atol=eps_level))
    end

    @testset "errors" begin
        constrain_method = :wrong
        @test_throws Exception filletcurve(circlepoints(5, 12); constrain_method=constrain_method)
    end
end

@testset "squircle" verbose = true begin
    eps_level = 1e-6
    @testset "pure circle" begin
        r = 2.0
        n = 40
        τ = 0.0
        Vs = squircle(r, n, τ; dir=:acw)
        Vc = circlepoints(r, n; dir=:acw)
        @test isapprox(Vs, Vc, atol=eps_level)
        @test Vs isa Vector{Point3{Float64}}
        @test length(Vs) == n
    end

    @testset "pure square" begin
        r = 2.0
        n = 40
        τ = 1.0
        Vs = squircle(r, n, τ; dir=:acw)
        L = curve_length(Vs; close_loop=true)
        @test isapprox(L[end], 8*r, atol=eps_level) # Check if length matches circumference of square
        @test Vs isa Vector{Point3{Float64}}
        @test length(Vs) == n
    end

    @testset "squircle" begin
        r = 2.0
        n = 20
        τ = 0.5
        Vs = squircle(r, n, τ; dir=:cw)

        @test isapprox(Vs, Point{3,Float64}[[2.0, 0.0, 0.0], [1.984096125555336, -0.6446719104123261, 0.0],
            [1.8872082689566554, -1.3711370666003893, 0.0], [1.3711370666003893, -1.8872082689566554, 0.0],
            [0.6446719104123261, -1.9840961255553358, 0.0], [0.0, -0.0, 0.0], [-0.6446719104123261, -1.9840961255553367, 0.0],
            [-1.3711370666003886, -1.8872082689566547, 0.0], [-1.8872082689566552, -1.3711370666003895, 0.0],
            [-1.9840961255553362, -0.6446719104123263, 0.0], [-0.0, -0.0, 0.0], [-1.9840961255553362, 0.6446719104123259, 0.0],
            [-1.8872082689566547, 1.3711370666003886, 0.0], [-1.3711370666003895, 1.8872082689566552, 0.0],
            [-0.6446719104123263, 1.9840961255553355, 0.0], [-0.0, 0.0, 0.0], [0.6446719104123257, 1.984096125555336, 0.0],
            [1.3711370666003886, 1.887208268956655, 0.0], [1.8872082689566554, 1.3711370666003901, 0.0],
            [1.984096125555336, 0.6446719104123266, 0.0]], atol=eps_level)
        @test Vs isa Vector{Point3{Float64}}
        @test length(Vs) == n
    end
end

@testset "circlerange" verbose = true begin
    eps_level = 1e-8

    @testset "Errors" begin
        n = 25
        @test_throws ArgumentError circlerange(n; dir=:wrong)
    end

    @testset "Radians" begin
        n = 6
        a = circlerange(n; dir=:acw, deg=false)
        @test a isa StepRangeLen{Float64,Base.TwicePrecision{Float64},Base.TwicePrecision{Float64},Int64}
        @test length(a) == n
        @test isapprox(collect(a), [0.0, 1.0471975511965979, 2.0943951023931957, 3.141592653589793, 4.188790204786391, 5.235987755982989], atol=eps_level)

        n = 6
        a = circlerange(n; dir=:cw, deg=false)
        @test a isa StepRangeLen{Float64,Base.TwicePrecision{Float64},Base.TwicePrecision{Float64},Int64}
        @test length(a) == n
        @test isapprox(collect(a), [0.0, -1.0471975511965979, -2.0943951023931957, -3.141592653589793, -4.188790204786391, -5.235987755982989], atol=eps_level)
    end

    @testset "Degrees" begin
        n = 6
        a = circlerange(n; dir=:acw, deg=true)
        @test a isa StepRangeLen{Float64,Base.TwicePrecision{Float64},Base.TwicePrecision{Float64},Int64}
        @test length(a) == n
        @test isapprox(collect(a), [0.0, 60.0, 120.0, 180.0, 240.0, 300.0], atol=eps_level)

        n = 6
        a = circlerange(n; dir=:cw, deg=true)
        @test a isa StepRangeLen{Float64,Base.TwicePrecision{Float64},Base.TwicePrecision{Float64},Int64}
        @test length(a) == n
        @test isapprox(collect(a), [0.0, -60.0, -120.0, -180.0, -240.0, -300.0], atol=eps_level)
    end

end

# Function to create a "zig-zag" curve with known angles for testing
function createAngleTestMesh(B; face_type=:quad)
    r = 1.0
    V = Vector{Point{3,Float64}}()
    push!(V, [0.0, 0.0, 0.0])
    for b in B
        push!(V, V[end]+[r, 0.0, 0.0])
        push!(V, V[end]+[r*cosd(b), r*sind(b), 0.0])
    end
    push!(V, V[end]+[r, 0.0, 0.0])

    F, V = extrudecurve(V; extent=1, direction=:positive, n=Vec{3,Float64}(0.0, 0.0, -1.0), close_loop=false, face_type=face_type)
    return F, V
end

@testset "edgefaceangles" verbose = true begin
    eps_level = 1e-8

    @testset "Single triangle face" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        V = [Point{3,Float64}(x, 0.0, 0.0) for x in range(0.0, 1.0, 3)]
        A, E, con_E2F = edgefaceangles(F, V; deg=true)
        @test all(isnan.(A))
        @test length(A) == length(E)
    end

    @testset "Single quad face" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        V = [Point{3,Float64}(x, 0.0, 0.0) for x in range(0.0, 1.0, 4)]
        A, E, con_E2F = edgefaceangles(F, V; deg=true)
        @test all(isnan.(A))
        @test length(A) == length(E)
    end

    @testset "Cube" begin
        F, V = cube(sqrt(3))
        A, E, con_E2F = edgefaceangles(F, V; deg=true)
        @test all(A .== -90.0)
        @test length(A) == length(E)
    end

    @testset "Tetrahedron" begin
        F, V = tetrahedron(1.0)
        A, E, con_E2F = edgefaceangles(F, V; deg=true)
        @test all(isapprox.(A, -109.47122063449069, atol=eps_level))
        @test length(A) == length(E)
    end

    @testset "Icosahedron" begin
        F, V = icosahedron(1.0)
        A, E, con_E2F = edgefaceangles(F, V; deg=true)
        @test all(isapprox.(A, -41.81031489577861, atol=eps_level))
        @test length(A) == length(E)
    end

    @testset "Geosphere" begin
        nRefine = 1
        r = 1.0
        F, V = geosphere(nRefine, r)
        A, E, con_E2F = edgefaceangles(F, V; deg=true)
        @test isapprox(minimum(A), -22.4589239152745, atol=eps_level)
        @test isapprox(maximum(A), -18.0291021111694, atol=eps_level)
        @test length(A) == length(E)

        nRefine = 1
        r = 1.0
        F, V = geosphere(nRefine, r)
        A, E, con_E2F = edgefaceangles(F, V; deg=false)
        @test isapprox(minimum(A), -0.391982168776436, atol=eps_level)
        @test isapprox(maximum(A), -0.31466719301816676, atol=eps_level)
        @test length(A) == length(E)
    end

    @testset "Degrees" begin
        B = [170.0, 150.0, 135.0, 90.0, 75.0, 60.0, 45.0, -45.0, -60.0, -75, -90.0, -135.0, -150.0, -170.0]
        F, V = createAngleTestMesh(B; face_type=:quad)
        A, E, con_E2F = edgefaceangles(F, V; deg=true)
        A_not_nan = A[.~isnan.(A)]
        @test isapprox(A_not_nan, [170, -170, 150, -150, 135, -135, 90, -90, 75, -75, 60, -60, 45, -45, -45, 45, -60, 60, -75, 75, -90, 90, -135, 135, -150, 150, -170, 170], atol=eps_level)
        @test length(A) == length(E)
    end

    @testset "Radians" begin
        B = [170.0, 150.0, 135.0, 90.0, 75.0, 60.0, 45.0, -45.0, -60.0, -75, -90.0, -135.0, -150.0, -170.0]
        F, V = createAngleTestMesh(B; face_type=:quad)
        A, E, con_E2F = edgefaceangles(F, V; deg=false)
        A_not_nan = A[.~isnan.(A)]
        @test isapprox(A_not_nan, [2.9670597283903604, -2.9670597283903604, 2.6179938779914944, -2.6179938779914944, 2.356194490192345, -2.356194490192345, 1.5707963267948966, -1.5707963267948966, 1.3089969389957472, -1.3089969389957472, 1.0471975511965976, -1.0471975511965976, 0.7853981633974483, -0.7853981633974483, -0.7853981633974483, 0.7853981633974483, -1.0471975511965976, 1.0471975511965976, -1.3089969389957472, 1.3089969389957472, -1.5707963267948966, 1.5707963267948966, -2.356194490192345, 2.356194490192345, -2.6179938779914944, 2.6179938779914944, -2.9670597283903604, 2.9670597283903604], atol=eps_level)
        @test length(A) == length(E)
    end
end

@testset "faceanglesegment" verbose = true begin
    eps_level = 1e-8

    @testset "Single triangle face" begin
        F = [TriangleFace{Int}(1, 2, 3)]
        V = [Point{3,Float64}(x, 0.0, 0.0) for x in range(0.0, 1.0, 3)]
        G = faceanglesegment(F, V; deg=true, angleThreshold=22.5, indStart=1)
        @test G == [1]
        @test length(G) == length(F)
    end

    @testset "Single quad face" begin
        F = [QuadFace{Int}(1, 2, 3, 4)]
        V = [Point{3,Float64}(x, 0.0, 0.0) for x in range(0.0, 1.0, 4)]
        G = faceanglesegment(F, V; deg=true, angleThreshold=22.5, indStart=1)
        @test G == [1]
        @test length(G) == length(F)
    end

    @testset "Cube" begin
        F, V = cube(sqrt(3))

        # Each face should have own group label
        angleThreshold = 22.5
        G = faceanglesegment(F, V; deg=true, angleThreshold=angleThreshold, indStart=1)
        @test isapprox(G, collect(1:length(F)), atol=eps_level)
        @test length(G) == length(F)

        # Should be single group
        angleThreshold = 110
        G = faceanglesegment(F, V; deg=true, angleThreshold=angleThreshold, indStart=1)
        @test isapprox(G, ones(length(F)), atol=eps_level)
        @test length(G) == length(F)
    end

    @testset "Tetrahedron" begin
        F, V = tetrahedron(1.0)

        # Each face should have own group label
        angleThreshold = 22.5
        G = faceanglesegment(F, V; deg=true, angleThreshold=angleThreshold, indStart=1)
        @test isapprox(G, collect(1:length(F)), atol=eps_level)
        @test length(G) == length(F)

        # Should be single group
        angleThreshold = 110
        G = faceanglesegment(F, V; deg=true, angleThreshold=angleThreshold, indStart=1)
        @test isapprox(G, ones(length(F)), atol=eps_level)
        @test length(G) == length(F)
    end

    @testset "Icosahedron" begin
        F, V = icosahedron(1.0)

        # Each face should have own group label
        angleThreshold = 22.5
        G = faceanglesegment(F, V; deg=true, angleThreshold=angleThreshold, indStart=1)
        @test isapprox(G, collect(1:length(F)), atol=eps_level)
        @test length(G) == length(F)

        # Should be single group
        angleThreshold = 110
        G = faceanglesegment(F, V; deg=true, angleThreshold=angleThreshold, indStart=1)
        @test isapprox(G, ones(length(F)), atol=eps_level)
        @test length(G) == length(F)
    end

    @testset "Degrees" begin
        B = [170.0, 150.0, 135.0, 90.0, 75.0, 60.0, 45.0, -45.0, -60.0, -75, -90.0, -135.0, -150.0, -170.0]
        F, V = createAngleTestMesh(B; face_type=:quad)
        G = faceanglesegment(F, V; deg=true, angleThreshold=22.5, indStart=1)
        m = 1+length(B)*2
        @test isapprox(G, collect(1:m), atol=eps_level)
        @test length(G) == length(F)
    end

    @testset "Radians" begin
        B = [170.0, 150.0, 135.0, 90.0, 75.0, 60.0, 45.0, -45.0, -60.0, -75, -90.0, -135.0, -150.0, -170.0]
        F, V = createAngleTestMesh(B; face_type=:quad)
        G = faceanglesegment(F, V; deg=false, angleThreshold=22.5*(pi/180), indStart=1)
        m = 1+length(B)*2
        @test isapprox(G, collect(1:m), atol=eps_level)
        @test length(G) == length(F)
    end
end

@testset "eulerchar" verbose = true begin
    # Triangulated sphere with X=2
    X = 2
    n = 2
    r = 2.5
    F, V = geosphere(n, r)
    E = meshedges(F; unique_only=true)
    @test eulerchar(F) == X
    @test eulerchar(F, V) == X
    @test eulerchar(F, V, E) == X
    n = 3
    F, V = geosphere(n, r)
    @test eulerchar(F, V) == X

    # Quad cube X = 2
    X = 2
    r = 2.5
    F, V = cube(r)
    E = meshedges(F; unique_only=true)
    @test eulerchar(F) == X
    @test eulerchar(F, V) == X
    @test eulerchar(F, V, E) == X
    n = 3
    F, V = subquad(F, V, n)
    @test eulerchar(F, V) == X

    # dodecahedron (pentagonal faces)
    X = 2
    r = 2.5
    F, V = dodecahedron(r)
    E = meshedges(F; unique_only=true)
    @test eulerchar(F) == X
    @test eulerchar(F, V) == X
    @test eulerchar(F, V, E) == X

    # Triangulated disc with X=1
    X = 1
    n=2
    r=2.5
    F, V = tridisc(r, 3)
    E = meshedges(F; unique_only=true)
    @test eulerchar(F) == X
    @test eulerchar(F, V) == X
    @test eulerchar(F, V, E) == X

    # Triangulated disc with central hole X=0
    X = 0
    n=2
    r=2.5
    F, V = tridisc(r, 3)
    VF = simplexcenter(F, V)
    RF = norm.(VF)
    F = F[RF .> r/2]
    F, V = remove_unused_vertices(F, V)
    E = meshedges(F; unique_only=true)
    @test eulerchar(F) == X
    @test eulerchar(F, V) == X
    @test eulerchar(F, V, E) == X
end

@testset "rhombicdodecahedronfoam" verbose = true begin
    # rhombicdodecahedronfoam(w::T,n::Union{Tuple{Vararg{Int, 3}}, Array{Int, 3}}; merge = true, orientation = :align) where T<:Real
    w = 2.1
    n = (3, 4, 5)
    E, V = rhombicdodecahedronfoam(w, n)

    m = ceil(Int, n[3]/2)
    k = m*(n[1]*n[2]) + (n[3]-m)*((n[1]-1)*(n[2]-1))

    @test isa(E, Vector{Rhombicdodeca14{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(E) == k

    E, V = rhombicdodecahedronfoam(w, n; merge=false, orientation=:align)
    @test length(E) == k
    @test length(V) == k*14

    ind = elements2indices(E[1])
    v_min = minp(V[ind])
    v_max = maxp(V[ind])
    @test v_max[1]-v_min[1] == w

    E, V = rhombicdodecahedronfoam(w, n; merge=false, orientation=:diagonal)
    k = prod(n) + (n[1]-1) * (n[2]-1) * n[3] + (n[1]-1) * n[2] * (n[3]-1) + n[1] * (n[2]-1) * (n[3]-1)
    @test length(E) == k
    @test length(V) == k*14
end

@testset "truncatedoctahedron" verbose = true begin
    eps_level = 1e-6

    w = 1.0
    F, V = truncatedoctahedron(w)
    ind = round.(Int, range(1, length(V), 6))

    @test isa(F, Tuple)
    @test isa(F[1], Vector{NgonFace{6,Int64}})
    @test isa(F[2], Vector{QuadFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F[1]) == 8
    @test length(F[2]) == 6
    @test isapprox(V[ind], Point{3,Float64}[[0.5, -0.25, 0.0], [0.25, -0.0, -0.5], [0.0, 0.5, 0.25], [-0.0, -0.25, -0.5], [0.25, -0.0, 0.5], [-0.25, 0.0, 0.5]], atol=eps_level)

    Vt = deepcopy(V)
    w = π
    F, V = truncatedoctahedron(w)
    @test isapprox(V, Vt .* w, atol=eps_level)
end

@testset "kelvinfoam" verbose = true begin
    eps_level = 1e-6

    w = 2.1
    n = (3, 4, 5)
    E, V = kelvinfoam(w, n)

    m = ceil(Int, n[3]/2)
    k = m*(n[1]*n[2]) + (n[3]-m)*((n[1]-1)*(n[2]-1))

    @test isa(E, Vector{Truncatedocta24{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(E) == k

    E, V = kelvinfoam(w, n; merge=false)
    @test length(E) == k
    @test length(V) == k*24

    ind = elements2indices(E[1])
    v_min = minp(V[ind])
    v_max = maxp(V[ind])
    @test v_max[1]-v_min[1] == w

    ind = round.(Int, range(1, length(V), 6))
    @test isapprox(V[ind], Point{3,Float64}[[1.05, -0.525, 0.0], [4.2, 1.5750000000000002, -1.05], [0.525, 3.1500000000000004, 2.1], [3.6750000000000003, 5.25, 2.1], [0.0, 5.25, 4.7250000000000005], [3.6750000000000003, 6.300000000000001, 5.25]], atol=eps_level)
end

@testset "minp" verbose = true begin
    V = gridpoints(range(-1.0, pi, 3), range(-pi, 1.0, 2), range(2.0, 3.0, 5))
    @test minp(V) == [-1.0, -pi, 2.0]
end

@testset "maxp" verbose = true begin
    V = gridpoints(range(-1.0, pi, 3), range(-pi, 1.0, 2), range(2.0, 3.0, 5))
    @test maxp(V) == [pi, 1.0, 3.0]
end

@testset "ntrapezohedron" verbose = true begin
    eps_level = 1e-6

    r = 2.1
    n = 6
    F, V = ntrapezohedron(n, r)
    ind = round.(Int, range(1, length(V), 6))
    @test isa(F, Vector{QuadFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == 2*n
    @test isapprox(V[ind], Point{3,Float64}[[2.1000000000000005, 0.0, -0.3288297781786662], [1.2858791391047212e-16, 2.1000000000000005, 0.3288297781786662], [-1.8186533479473213, 1.050000000000001, 0.3288297781786662], [-1.0500000000000012, -1.8186533479473213, -0.3288297781786662], [1.049999999999999, -1.8186533479473224, -0.3288297781786662], [0.0, 0.0, 4.580007978638879]], atol=eps_level)
end

@testset "spacing2numvertices" verbose = true begin
    r = 2.0 # radius
    n = 3 # Number of refinement iterations
    F, V = geosphere(n, r)
    pointSpacing = pointspacingmean(F, V)
    pointSpacingDesired = pointSpacing/4.0

    n2 = n+2
    F2, V2 = geosphere(n2, r)
    pointSpacingTrue = pointspacingmean(F2, V2)

    NV = spacing2numvertices(F, V, pointSpacingDesired)

    @test isa(NV, Int)
    @test abs(NV-length(V2))<length(V2)/100
    @test abs(pointSpacingTrue-pointSpacingDesired)<pointSpacingDesired/100

    r = 2.0 # radius
    n = 5 # Number of refinement iterations
    F, V = geosphere(n, r)
    pointSpacing = pointspacingmean(F, V)
    pointSpacingDesired = pointSpacing*4

    n2 = n-2
    F2, V2 = geosphere(n2, r)
    pointSpacingTrue = pointspacingmean(F2, V2)

    NV = spacing2numvertices(F, V, pointSpacingDesired)

    @test isa(NV, Int)
    @test abs(NV-length(V2))<length(V2)/100
    @test abs(pointSpacingTrue-pointSpacingDesired)<pointSpacingDesired/100
end

@testset "joingeom" verbose = true begin
    n1 = 3 # Number of refinement iterations
    F1, V1 = geosphere(n1, 1.0)
    n2 = 2 # Number of refinement iterations
    F2, V2 = geosphere(n2, 1.0)
    n3 = 4 # Number of refinement iterations
    F3, V3 = geosphere(n3, 1.0)

    @testset "Errors" begin
        @test_throws Exception joingeom(F1)
        @test_throws Exception joingeom(F1, V1, V2)
        @test_throws Exception joingeom([F1, F2], [V1])
    end

    @testset "Single face/vertex set" begin
        F, V, C = joingeom(F1, V1)
        @test typeof(F) == typeof(F1)
        @test typeof(V) == typeof(V1)
        @test length(F) == length(F1)
        @test length(V) == length(V1)
    end

    @testset "Two face/vertex sets" begin
        F, V, C = joingeom(F1, V1, F2, V2)
        @test typeof(F) == typeof(F1)
        @test typeof(V) == typeof(V1)
        @test length(F) == length(F1)+length(F2)
        @test length(V) == length(V1)+length(V2)
    end

    @testset "Three face/vertex sets" begin
        F, V, C = joingeom(F1, V1, F2, V2, F3, V3)
        @test typeof(F) == typeof(F1)
        @test typeof(V) == typeof(V1)
        @test length(F) == length(F1)+length(F2)+length(F3)
        @test length(V) == length(V1)+length(V2)+length(V3)
    end

    @testset "Single face/vertex set split" begin
        F, V, C = joingeom([F1], [V1])
        @test typeof(F) == typeof(F1)
        @test typeof(V) == typeof(V1)
        @test length(F) == length(F1)
        @test length(V) == length(V1)
    end

    @testset "Two face/vertex sets split" begin
        F, V, C = joingeom([F1, F2], [V1, V2])
        @test typeof(F) == typeof(F1)
        @test typeof(V) == typeof(V1)
        @test length(F) == length(F1)+length(F2)
        @test length(V) == length(V1)+length(V2)
    end

    @testset "Three face/vertex sets split" begin
        F, V, C = joingeom([F1, F2, F3], [V1, V2, V3])
        @test typeof(F) == typeof(F1)
        @test typeof(V) == typeof(V1)
        @test length(F) == length(F1)+length(F2)+length(F3)
        @test length(V) == length(V1)+length(V2)+length(V3)
    end

end

@testset "quadbox" verbose = true begin
    eps_level = 1e-6
    pointSpacing = 0.5
    boxDim = [2.5, 3.1, 4] # Dimensions for the box in each direction
    boxEl = ceil.(Int, boxDim ./ pointSpacing) # Number of elements to use in each direction 
    F, V, C = quadbox(boxDim, boxEl)
    V_min = minp(V)
    V_max = maxp(V)
    @test typeof(F) == Vector{QuadFace{Int64}}
    @test typeof(V) == Vector{Point{3,Float64}}
    @test isapprox(V_min, -boxDim/2.0, atol=eps_level)
    @test isapprox(V_max, boxDim/2.0, atol=eps_level)
end

@testset "tribox" verbose = true begin
    eps_level = 1e-6
    boxDim = [2.5, 3.1, 4] # Dimensions for the box in each direction
    pointSpacing = 0.5
    F, V, C = tribox(boxDim, pointSpacing)
    V_min = minp(V)
    V_max = maxp(V)
    @test typeof(F) == Vector{TriangleFace{Int64}}
    @test typeof(V) == Vector{Point{3,Float64}}
    @test isapprox(V_min, -boxDim/2.0, atol=eps_level)
    @test isapprox(V_max, boxDim/2.0, atol=eps_level)
end

@testset "Comodo._faces2box" verbose = true begin
    pointSpacing = 0.5
    boxDim = [2.5, 3.1, 4] # Dimensions for the box in each direction
    boxEl = ceil.(Int, boxDim ./ pointSpacing) # Number of elements to use in each direction 
    F12, V12 = quadplate(boxDim[[1, 2]], boxEl[[1, 2]]; orientation=:up)
    F22, V22 = quadplate(boxDim[[1, 3]], boxEl[[1, 3]]; orientation=:up)
    F32, V32 = quadplate(boxDim[[3, 2]], boxEl[[3, 2]]; orientation=:up)
    F, V, C = Comodo._faces2box(F12, V12, F22, V22, F32, V32, boxDim)

    @test typeof(F) == typeof(F12)
    @test typeof(V) == typeof(V12)
    @test isempty(boundaryedges(F)) # No boundary edges 
    @test length(C) == length(F)
    @test unique(C) == collect(1.0:1.0:6.0) # Contains the 6 labels        
end

@testset "tetbox" verbose = true begin
    eps_level = 1e-6
    boxDim = [2.5, 3.1, 4] # Dimensions for the box in each direction
    pointSpacing = 0.5
    E, V, Fb, Cb = tetbox(boxDim, pointSpacing)
    V_min = minp(V)
    V_max = maxp(V)
    @test typeof(E) == Vector{Tet4{Int64}}
    @test typeof(Fb) == Vector{TriangleFace{Int64}}
    @test typeof(V) == Vector{Point{3,Float64}}
    @test isapprox(V_min, -boxDim/2.0, atol=eps_level)
    @test isapprox(V_max, boxDim/2.0, atol=eps_level)
    @test length(Fb) == length(Cb)
    @test unique(Cb) == collect(1.0:1.0:6.0) # Contains the 6 labels    
end

@testset "pad3" verbose = true begin
    A = rand(5, 3, 4)

    padAmount = 2
    padValue = -2.0
    B = pad3(A; padAmount=padAmount, padValue=padValue)

    siz_A = size(A)
    siz_B = size(B)
    @test siz_B == siz_A .+ 2*padAmount # Size is correct
    @test typeof(A) == typeof(B) # Types match
    # Centre features A
    @test all(B[(padAmount+1):(end-padAmount), (padAmount+1):(end-padAmount), (padAmount+1):(end-padAmount)] == A)
    # Padded parts are padValue
    @test all(B[1:padAmount, :, :] .== padValue)
    @test all(B[:, 1:padAmount, :] .== padValue)
    @test all(B[:, :, 1:padAmount] .== padValue)
    @test all(B[(end-padAmount+1):end, :, :] .== padValue)
    @test all(B[:, (end-padAmount+1):end, :] .== padValue)
    @test all(B[:, :, (end-padAmount+1):end] .== padValue)
end

@testset "getisosurface" verbose = true begin
    epsLevel = 1e-4

    # Define sphere using distance function
    nSteps = 75
    xr, yr, zr = ntuple(_->range(-1.0, 1.0, nSteps), 3)
    A = [norm((x, y, z)) for x in xr, y in yr, z in zr]

    # Get isosurface of sphere
    level = 0.5
    cap = false
    F, V = getisosurface(A; x=xr, y=yr, z=zr, level=level, cap=cap, padValue=1e8)

    # Check types
    @test typeof(F) == Vector{TriangleFace{Int64}}
    @test typeof(V) == Vector{Point{3,Float64}}

    # Output geometry checks
    @test isapprox(mean(V), [0.0, 0.0, 0.0], atol=epsLevel) # Is centered on origin
    @test isapprox(mean(norm.(V)), level, atol=epsLevel) #  Has expected mean radius

    # Get isosurface of sphere protruding from boundary (creating holes)
    level = 1.25 # Large level=radius such that sphere is too big for domain
    cap = false
    F, V = getisosurface(A; x=xr, y=yr, z=zr, level=level, cap=cap, padValue=1e8)

    # Output geometry checks
    @test isapprox(mean(V), [0.0, 0.0, 0.0], atol=epsLevel) # Is centered on origin
    @test isapprox(mean(norm.(V)), level, atol=epsLevel) #  Has expected mean radius
    @test length(boundaryedges(F)) > 0 # Has boundary edges due to holes

    # Get isosurface with caps
    level = 1.25 # Large level=radius such that sphere is too big for domain
    cap = true
    F, V = getisosurface(A; x=xr, y=yr, z=zr, level=level, cap=cap, padValue=1e8)
    @test length(boundaryedges(F)) == 0 # Is merged/closed due to caps

    # Get isosurface with caps and no padValue supplied
    level = 1.25 # Large level=radius such that sphere is too big for domain
    cap = true
    F, V = getisosurface(A; x=xr, y=yr, z=zr, level=level, cap=cap, padValue=nothing)
    @test length(boundaryedges(F)) == 0 # Is merged/closed due to caps

    F, V = getisosurface(A; level=level, cap=cap)
    @test length(boundaryedges(F)) == 0 # Is merged/closed due to caps

    F, V = getisosurface(A; level=level, cap=false)
    @test length(boundaryedges(F)) > 0 # Is not merged/closed

    gyroid(v) = cos(v[1])*sin(v[2])+cos(v[2])*sin(v[3])+cos(v[3])*sin(v[1])
    nSteps = 50
    np = 3 # Number of "periods"
    xr, yr, zr = ntuple(_->range(0, 2*pi*np, nSteps), 3)
    A = [gyroid((x, y, z)) for x in xr, y in yr, z in zr]

    level = 0.0
    cap = true
    F, V = getisosurface(A; level=level, cap=cap)
    @test length(boundaryedges(F)) == 0 # Is merged/closed due to caps

    level = -0.1
    cap = true
    F, V = getisosurface(A; level=level, cap=cap)
    @test length(boundaryedges(F)) == 0 # Is merged/closed due to caps

    level = 0.1
    cap = true
    F, V = getisosurface(A; level=level, cap=cap)
    @test length(boundaryedges(F)) == 0 # Is merged/closed due to caps
end

@testset "stepfunc" verbose = true begin
    eps_level = 1e-8

    t = [-10.0, 0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0, 10]
    a = 1.0
    b = 3.0

    fade = stepfunc(:Perlin)
    v = fade.(a, b, t)
    @test isa(v, Vector{Float64})
    @test isapprox(v, [0.0, 0.0, 1.01712, 1.20703125, 2.0, 2.79296875, 2.9828799999999993, 1.0, 1.0], atol=eps_level)

    fade = stepfunc(:linear)
    v = fade.(a, b, t)
    @test isa(v, Vector{Float64})
    @test isapprox(v, [0.0, 0.0, 1.2000000000000002, 1.5, 2.0, 2.5, 2.8000000000000003, 1.0, 1.0], atol=eps_level)

    fade = stepfunc(:smoothstep)
    v = fade.(a, b, t)
    @test isa(v, Vector{Float64})
    @test isapprox(v, [0.0, 0.0, 1.056, 1.3125, 2.0, 2.6875, 2.944, 1.0, 1.0], atol=eps_level)

    fade = stepfunc(:cosine)
    v = fade.(a, b, t)
    @test isa(v, Vector{Float64})
    @test isapprox(v, [0.0, 0.0, 1.0489434837048466, 1.2928932188134523, 1.9999999999999998, 2.707106781186547, 2.9510565162951536, 1.0, 1.0], atol=eps_level)

    @test isa(fade, Function)
    @test_throws Exception stepfunc(:wrong)
end

@testset "perlin_noise" verbose = true begin
    eps_level = 1e-8

    # Define grid
    size_grid = (25, 30) # grid size
    sampleFactor = 30 # Pixel sample factor wrt grid
    pixelSize = 1/sampleFactor # Pixel size assuming grid has unit steps

    M = perlin_noise(size_grid, sampleFactor; type=:Perlin)

    @test isa(M, Matrix{Float64})
    @test size(M) == (size_grid .- 1) .* sampleFactor
    @test_throws Exception perlin_noise(size_grid, sampleFactor; type=:wrong)
end

@testset "removepoints" verbose = true begin
    n = 15
    V = rand(Point{3,Float64}, n)
    V_ori = deepcopy(V)
    indRemove = [1, 5, 10] # Indices to remove
    V, indFix = removepoints(V, indRemove)
    indMap = [2, 6, 11, 10]
    indMapped = [1, 4, 8, 0]
    @test V == V_ori[setdiff(collect(1:n), indRemove)]
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == n-length(indRemove)
    @test indFix[indMap] == indMapped
end

@testset "inpolygon" verbose = true begin
    # Square
    V = [Point{3,Float64}(-1.0, 1.0, 0.0), Point{3,Float64}(1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, -1.0, 0.0), Point{3,Float64}(-1.0, -1.0, 0.0)]

    p_in = Point{3,Float64}(0.0, 0.0, 0.0)
    p_on = Point{3,Float64}(1.0, 0.0, 0.0)
    p_out = Point{3,Float64}(2.0, 0.0, 0.0)
    p_corner = V[1]
    @test inpolygon(p_in, V) == 1
    @test inpolygon(p_on, V) == 0
    @test inpolygon(p_out, V) == -1
    @test inpolygon(p_corner, V) == 0

    # Test other flag options 
    # Strings
    in_flag = "green"
    on_flag = "blue"
    out_flag = "red"
    @test inpolygon(p_in, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == "green"
    @test inpolygon(p_on, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == "blue"
    @test inpolygon(p_out, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == "red"
    @test inpolygon(p_corner, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == "blue"

    # Symbols
    in_flag = :in
    on_flag = :on
    out_flag = :out
    @test inpolygon(p_in, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == :in
    @test inpolygon(p_on, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == :on
    @test inpolygon(p_out, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == :out
    @test inpolygon(p_corner, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == :on

    # Boolean
    in_flag = true
    on_flag = false
    out_flag = false
    @test inpolygon(p_in, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == true
    @test inpolygon(p_on, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == false
    @test inpolygon(p_out, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == false
    @test inpolygon(p_corner, V; atol=1e-6, in_flag=in_flag, on_flag=on_flag, out_flag=out_flag) == false

    # Testing vector of points

    # Create example points for a "bow-tie"
    w = 0.1
    V = [Point{3,Float64}(-w, 0.0, 0.0), Point{3,Float64}(-1-w, 1.0, 0.0),
        Point{3,Float64}(1+w, 1.0, 0.0), Point{3,Float64}(w, 0.0, 0.0),
        Point{3,Float64}(1+w, -1.0, 0.0), Point{3,Float64}(-1-w, -1.0, 0.0)]

    # Create query points on a simple grid which includes on edge and on vertex points
    np=7
    xRange = range(-1.0-w, 1.0+w, np)
    yRange = range(-1.0, 1.0, np)
    Vq = collect(gridpoints(xRange, yRange, [0.0]))

    # Add some co-linear on edge points 
    Vq_add = [(0.25*V[i] + 0.75*V[i+1]) for i in 1:(length(V)-1)]
    append!(Vq, Vq_add)
    Vq_add = [(0.75*V[i] + 0.25*V[i+1]) for i in 1:(length(V)-1)]
    append!(Vq, Vq_add)

    # Add some co-linear off edge points
    Vq_add = [(V[i] + 1.25*(V[i+1]-V[i])) for i in 1:(length(V)-1)]
    append!(Vq, Vq_add)
    Vq_add = [(V[i] - 0.25*(V[i+1]-V[i])) for i in 1:(length(V)-1)]
    append!(Vq, Vq_add)

    # Add offset points (same y-direction)
    Vq_add = [v .+ Point{3,Float64}(-0.5, 0.0, 0.0) for v in V]
    append!(Vq, Vq_add)
    Vq_add = [v .+ Point{3,Float64}(0.5, 0.0, 0.0) for v in V]
    append!(Vq, Vq_add)

    #Add copy of polygon points (fully same coordinates)
    append!(Vq, deepcopy(V))

    # Do the inpolygon check for all query points 
    F = inpolygon(Vq, V)
    @test F == [0, 0, 0, 0, 0, 0, 0, -1, 1, 1, 1, 1, 1, -1, -1, -1, 1, 1, 1, -1, -1, -1, -1, -1, 1, -1, -1, -1, -1, -1, 1, 1, 1, -1, -1, -1, 1, 1, 1, 1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 1, -1, -1, 1, -1, -1, 1, -1, -1, -1, 0, -1, 0, -1, -1, 0, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0]

    # Check for invariance in terms of polygon reversal
    F = inpolygon(Vq, reverse(V))
    @test F == [0, 0, 0, 0, 0, 0, 0, -1, 1, 1, 1, 1, 1, -1, -1, -1, 1, 1, 1, -1, -1, -1, -1, -1, 1, -1, -1, -1, -1, -1, 1, 1, 1, -1, -1, -1, 1, 1, 1, 1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 1, -1, -1, 1, -1, -1, 1, -1, -1, -1, 0, -1, 0, -1, -1, 0, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0]

    # With options
    F = [inpolygon(p, V; atol=1e-6, in_flag=1, on_flag=0, out_flag=-1) for p in Vq]
    @test F == [0, 0, 0, 0, 0, 0, 0, -1, 1, 1, 1, 1, 1, -1, -1, -1, 1, 1, 1, -1, -1, -1, -1, -1, 1, -1, -1, -1, -1, -1, 1, 1, 1, -1, -1, -1, 1, 1, 1, 1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 1, -1, -1, 1, -1, -1, 1, -1, -1, -1, 0, -1, 0, -1, -1, 0, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0]
end

@testset "_indexPair2sortedEdge" verbose = true begin
    e = Comodo._indexPair2sortedEdge(1, 2)
    @test e == LineFace{Int64}(1, 2)

    e = Comodo._indexPair2sortedEdge(2, 1)
    @test e == LineFace{Int64}(1, 2)
    @test typeof(e) <: LineFace{Int}
end

@testset "elementEdges" verbose = true begin
    # Test single tet4 element 
    E = [Tet4{Int}(1, 2, 3, 4)]
    edgeSet = elementEdges(E)
    @test edgeSet == LineFace{Int64}[LineFace{Int64}(1, 2), LineFace{Int64}(2, 3), LineFace{Int64}(1, 3), LineFace{Int64}(1, 4), LineFace{Int64}(2, 4), LineFace{Int64}(3, 4)]

    # Test single penta6 element 
    E = [Penta6{Int}(1, 2, 3, 4, 5, 6)]
    edgeSet = elementEdges(E)
    @test edgeSet == LineFace{Int64}[LineFace{Int64}(1, 2), LineFace{Int64}(2, 3), LineFace{Int64}(1, 3), LineFace{Int64}(4, 5), LineFace{Int64}(5, 6), LineFace{Int64}(4, 6), LineFace{Int64}(1, 4), LineFace{Int64}(2, 5), LineFace{Int64}(3, 6)]

    # Test single hex8 element 
    E = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8)]
    edgeSet = elementEdges(E)
    @test edgeSet == LineFace{Int64}[LineFace{Int64}(1, 2), LineFace{Int64}(2, 3), LineFace{Int64}(3, 4), LineFace{Int64}(1, 4), LineFace{Int64}(5, 6), LineFace{Int64}(6, 7), LineFace{Int64}(7, 8), LineFace{Int64}(5, 8), LineFace{Int64}(1, 5), LineFace{Int64}(2, 6), LineFace{Int64}(3, 7), LineFace{Int64}(4, 8)]
end

@testset "tet4_tet10" verbose = true begin
    # Test single element 
    E = [Tet4{Int}(1, 2, 3, 4)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.5, 1.0),
    ]
    E_tet10, V_tet10 = tet4_tet10(E, V)

    @test typeof(E_tet10) <: Vector{Tet10{Int}}
    @test E_tet10 == Tet10{Int64}[[1, 2, 3, 4, 5, 6, 7, 8, 9, 10]]
    @test V_tet10 == Point{3,Float64}[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 1.0], [0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [-0.5, 0.25, 0.5], [0.5, 0.25, 0.5], [0.0, 0.75, 0.5]]

    # Test multiple elements 
    E = [Tet4{Int}(1, 2, 3, 4), Tet4{Int}(2, 3, 4, 5), Tet4{Int}(6, 7, 8, 9)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.5, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
        Point{3,Float64}(4.0, 0.0, 0.0),
        Point{3,Float64}(3.0, 1.0, 0.0),
        Point{3,Float64}(3.0, 0.5, 1.0),
    ]
    E_tet10, V_tet10 = tet4_tet10(E, V)

    ind = round.(Int, range(1, length(V_tet10), 6))
    @test E_tet10 == Tet10{Int64}[[1, 2, 3, 4, 10, 11, 12, 13, 14, 15], [2, 3, 4, 5, 11, 15, 14, 16, 17, 18], [6, 7, 8, 9, 19, 20, 21, 22, 23, 24]]
    @test V_tet10[ind] == Point{3,Float64}[[-1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.75, 0.5], [3.0, 0.0, 0.0], [3.0, 0.75, 0.5]]
end

@testset "tet4_tet15" verbose = true begin
    # Test single element 
    E = [Tet4{Int}(1, 2, 3, 4)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.5, 1.0),
    ]
    E_tet15, V_tet15 = tet4_tet15(E, V)

    @test typeof(E_tet15) <: Vector{Tet15{Int}}
    @test E_tet15 == Tet15{Int64}[[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]]
    @test V_tet15 == Point{3,Float64}[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 1.0], [0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [-0.5, 0.25, 0.5], [0.5, 0.25, 0.5], [0.0, 0.75, 0.5], [0.0, 0.3333333333333333, 0.0], [0.0, 0.16666666666666666, 0.3333333333333333], [0.3333333333333333, 0.5, 0.3333333333333333], [-0.3333333333333333, 0.5, 0.3333333333333333], [0.0, 0.375, 0.25]]

    # Test multiple elements 
    E = [Tet4{Int}(1, 2, 3, 4), Tet4{Int}(2, 3, 4, 5), Tet4{Int}(6, 7, 8, 9)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.5, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
        Point{3,Float64}(4.0, 0.0, 0.0),
        Point{3,Float64}(3.0, 1.0, 0.0),
        Point{3,Float64}(3.0, 0.5, 1.0),
    ]
    E_tet15, V_tet15 = tet4_tet15(E, V)

    ind = round.(Int, range(1, length(V_tet15), 6))
    @test E_tet15 == Tet15{Int64}[[1, 2, 3, 4, 10, 11, 12, 13, 14, 15, 25, 26, 27, 28, 36], [2, 3, 4, 5, 11, 15, 14, 16, 17, 18, 27, 29, 30, 31, 37], [6, 7, 8, 9, 19, 20, 21, 22, 23, 24, 32, 33, 34, 35, 38]]
    @test V_tet15[ind] == Point{3,Float64}[[-1.0, 0.0, 0.0], [3.0, 1.0, 0.0], [1.0, 0.5, 0.5], [3.5, 0.25, 0.5], [0.6666666666666666, 0.5, 0.6666666666666666], [3.0, 0.375, 0.25]]
end

@testset "penta6_penta15" verbose = true begin
    # Test single element 
    E = [Penta6{Int}(1, 2, 3, 4, 5, 6)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.5, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
    ]
    E_penta15, V_penta15 = penta6_penta15(E, V)

    @test typeof(E_penta15) <: Vector{Penta15{Int}}
    @test E_penta15 == Penta15{Int64}[[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]]
    @test V_penta15 == Point{3,Float64}[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 1.0], [1.0, 1.0, 1.0], [2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.5, 0.75, 1.0], [1.5, 0.5, 0.5], [1.0, 0.25, 0.5], [-0.5, 0.25, 0.5], [1.0, 0.5, 0.5], [1.0, 0.5, 0.0]]

    # Test multiple elements 
    E = [Penta6{Int}(1, 2, 3, 4, 5, 6), Penta6{Int}(1, 2, 3, 7, 8, 9), Penta6{Int}(7, 8, 9, 4, 5, 6)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.5, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
        Point{3,Float64}(4.0, 0.0, 0.0),
        Point{3,Float64}(3.0, 1.0, 0.0),
        Point{3,Float64}(3.0, 0.5, 1.0),
    ]
    E_penta15, V_penta15 = penta6_penta15(E, V)

    ind = round.(Int, range(1, length(V_penta15), 6))
    @test E_penta15 == Penta15{Int64}[[1, 2, 3, 4, 5, 6, 10, 11, 12, 13, 14, 15, 16, 17, 18], [1, 2, 3, 7, 8, 9, 10, 11, 12, 19, 20, 21, 22, 23, 24], [7, 8, 9, 4, 5, 6, 19, 20, 21, 13, 14, 15, 25, 26, 27]]
    @test V_penta15[ind] == Point{3,Float64}[[-1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.5, 0.5, 0.0], [1.0, 0.5, 0.5], [1.5, 0.0, 0.0], [2.5, 0.25, 0.5]]
end

@testset "findindexin" verbose = true begin
    a = [6, 1, 2, 3, 4, 5, 11]
    b = collect(1:10)
    ind = findindexin(a, b)
    @test ind == [6, 1, 2, 3, 4, 5, 0]

    ind = findindexin(a, b; missingIndex=nothing)
    indOri = indexin(a, b)
    @test ind == [6, 1, 2, 3, 4, 5, nothing]
    @test ind == indOri

    a = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(4, 5, 6)]
    b = [TriangleFace{Int}(4, 5, 6), TriangleFace{Int}(1, 2, 4), TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(4, 5, 6)]
    ind = findindexin(a, b; missingIndex=nothing)

    indOri = indexin(a, b)
    @test ind == [3, 1]
    @test ind == indOri
end

@testset "hexagonline" verbose = true begin
    r = 2.5
    n1 = 11
    n2 = 20
    V1 = hexagonline(r, n1; type=:ufdf)
    V12 = hexagonline(r, n1)
    V2 = hexagonline(r, n2; type=:zigzag)
    q = r*sqrt(3)/2.0
    @test V1 == V12
    @test length(V1) == n1
    @test length(V2) == n2
    @test isa(V1, Vector{Point{3,Float64}})
    @test V1[2][2] == q
    @test V2[2][1] == q
    @test_throws Exception hexagonline(r, n1; type=:wrong)
end

@testset "hexagongrid" verbose = true begin
    r = 2.5
    n = (4, 7)
    V = hexagongrid(r, n)
    q = r*sqrt(3)/2.0
    w = r/2.0
    Vw = hexagongrid(r, n; weave=w)
    z = [v[3] for v in Vw]
    @test isa(V, Vector{Point{3,Float64}})
    @test V[2][1] == q
    @test maximum(z) == w
    @test minimum(z) == -w
end

@testset "hexagonmesh" verbose = true begin
    r = 2.5
    n = (4, 7)
    F, V = hexagonmesh(r, n)
    q = r*sqrt(3)/2.0
    w = r/2.0
    Fw, Vw = hexagonmesh(r, n; weave=w)
    z = [v[3] for v in Vw]
    @test isa(V, Vector{Point{3,Float64}})
    @test isa(F, Vector{NgonFace{6,Int}})
    @test F == Fw
    @test length(F) == prod(n)
    @test V[2][1] == q
    @test maximum(z) == w
    @test minimum(z) == -w

    r = 2.5
    n = (7, 4)
    F, V = hexagonmesh(r, n)
    @test isa(V, Vector{Point{3,Float64}})
    @test isa(F, Vector{NgonFace{6,Int}})
    @test length(F) == prod(n)
    @test V[2][1] == q

    r = 2.5
    n = (4, 4)
    F, V = hexagonmesh(r, n)
    @test isa(V, Vector{Point{3,Float64}})
    @test isa(F, Vector{NgonFace{6,Int}})
    @test length(F) == prod(n)
    @test V[2][1] == q

    r = 2.5
    n = (5, 5)
    F, V = hexagonmesh(r, n)
    @test isa(V, Vector{Point{3,Float64}})
    @test isa(F, Vector{NgonFace{6,Int}})
    @test length(F) == prod(n)
    @test V[2][1] == q
end

@testset "fromtomesh" verbose = true begin
    @testset "matched correspondence" verbose = true begin
        # Quads 
        h = 2.5
        plateDim1 = [2.0, 4.0]
        plateElem1 = [3, 5]
        orientation1 = :up
        F1, V1 = quadplate(plateDim1, plateElem1; orientation=orientation1)
        p = eltype(V1)(0.0, 0.0, h)
        V2 = [v+p for v in V1]
        num_steps = 8
        correspondence = :match

        En, Vn = fromtomesh(F1, V1, V2, num_steps; correspondence=correspondence)
        Enp = fromtomesh!(F1, V1, V2, num_steps; correspondence=correspondence)

        @test isa(En, Vector{Hex8{Int}})
        @test En == Enp
        @test Vn == Vn
        @test En[1] == [1, 2, 6, 5, 25, 26, 30, 29]
    end

    @testset "matched correspondence" verbose = true begin
        # Quads 
        h = 2.5
        plateDim1 = [2.0, 4.0]
        plateElem1 = [3, 5]
        orientation1 = :up
        F1, V1 = quadplate(plateDim1, plateElem1; orientation=orientation1)
        p = eltype(V1)(0.0, 0.0, h)
        V2 = [v+p for v in V1]
        num_steps = 8
        correspondence = :match

        @test_throws Exception fromtomesh(F1, V1, V2, num_steps; correspondence=:wrong)

        En, Vn = fromtomesh(F1, V1, V2, num_steps; correspondence=correspondence)
        Enp = fromtomesh!(F1, V1, V2, num_steps; correspondence=correspondence)

        @test isa(En, Vector{Hex8{Int}})
        @test length(En) == length(F1)*(num_steps-1)
        @test En == Enp
        @test Vn == Vn
        @test En[1] == [1, 2, 6, 5, 25, 26, 30, 29]
    end

    @testset "faces correspondence" verbose = true begin
        # Triangles 
        plateDim1 = [2.0, 4.0]
        pointSpacing = 0.5
        F1, V1 = triplate(plateDim1, pointSpacing)
        ind1 = unique(reduce(vcat, F1))
        p = eltype(V1)(0.0, 0.0, 15.0)
        V2 = [v+p for v in V1[ind1]]

        num_steps = 8
        correspondence = :faces

        En, Vn = fromtomesh(F1, V1, V2, num_steps; correspondence=correspondence)
        Enp = fromtomesh!(F1, V1, V2, num_steps; correspondence=correspondence)

        @test isa(En, Vector{Penta6{Int}})
        @test length(En) == length(F1)*(num_steps-1)
        @test En == Enp
        @test Vn == Vn
        @test En[1] == [1, 2, 6, 56, 57, 58]
    end

    @testset "Errors" verbose = true begin
        # Triangles 
        plateDim1 = [2.0, 4.0]
        pointSpacing = 0.5
        F1, V1 = triplate(plateDim1, pointSpacing)
        ind1 = unique(reduce(vcat, F1))
        p = eltype(V1)(0.0, 0.0, 15.0)
        V2 = [v+p for v in V1[ind1]]
        num_steps = 8
        correspondence = :faces
        @test_throws ArgumentError fromtomesh(F1, V1, V2, 0; correspondence=correspondence)

        F1 = [NgonFace{6,Int}(1, 2, 3, 4, 5, 6)]
        V1 = rand(Point{3,Float64}, length(F1[1]))
        V2 = V1
        correspondence = :match
        @test_throws ArgumentError fromtomesh(F1, V1, V2, num_steps; correspondence=correspondence)
    end
end

@testset "vectorpair_angle" verbose = true begin
    eps_level = 1e-6

    v1 = Point{3,Float64}(1.0, 0.0, 0.0)
    v2 = Point{3,Float64}(0.0, 1.0, 0.0)
    n = Vec{3,Float64}(0.0, 0.0, 1.0)

    a = vectorpair_angle(v1, v2, n; deg=false)
    @test isapprox(a, pi/2.0, atol=eps_level)

    a = vectorpair_angle(v1, v2, n; deg=true)
    @test isapprox(a, 90.0, atol=eps_level)

    v1 = Point{3,Float64}(1.0, 0.0, 0.0)
    v2 = Point{3,Float64}(1.0, 1.0, 0.0)
    n = Vec{3,Float64}(0.0, 0.0, 1.0)

    a = vectorpair_angle(v1, v2, n; deg=true)
    @test isapprox(a, 45.0, atol=eps_level)

    a = vectorpair_angle(v1, v2, -n; deg=true)
    @test isapprox(a, 315.0, atol=eps_level)
end

@testset "triangulateboundary" verbose = true begin
    @testset "<3 points" verbose = true begin
        eps_level = 1e-6
        n = 13
        V1 = collect(range(Point{3,Float64}(0.0, 0.0, 0.0), Point{3,Float64}(n, 0.0, 0.0), n))
        for i in 2:2:n
            V1[i] = Point{3,Float64}(V1[i][1], 1.0, 0.0)
        end
        ind1 = collect(1:length(V1))
        N1 = fill(Vec{3,Float64}(0.0, 0.0, 1.0), length(ind1))

        V2 = V1
        ind2 = ind1
        N2 = fill(Vec{3,Float64}(0.0, 0.0, -1.0), length(ind2))

        close_loop = false
        anglethreshold = 140.0

        F1n = triangulateboundary(V1, ind1[1:2], N1[1:2], anglethreshold; deg=true, close_loop=close_loop)

        @test isempty(F1n)
    end

    @testset "Open loop" verbose = true begin
        eps_level = 1e-6
        n = 13
        V1 = collect(range(Point{3,Float64}(0.0, 0.0, 0.0), Point{3,Float64}(n, 0.0, 0.0), n))
        for i in 2:2:n
            V1[i] = Point{3,Float64}(V1[i][1], 1.0, 0.0)
        end
        ind1 = collect(1:length(V1))
        N1 = fill(Vec{3,Float64}(0.0, 0.0, 1.0), length(ind1))

        V2 = V1
        ind2 = ind1
        N2 = fill(Vec{3,Float64}(0.0, 0.0, -1.0), length(ind2))

        close_loop = false
        anglethreshold = 140.0

        F1n = triangulateboundary(V1, ind1, N1, anglethreshold; deg=true, close_loop=close_loop)
        F1n2 = triangulateboundary(V1, ind1, N1, anglethreshold*(pi/180); deg=false, close_loop=close_loop)
        F2n = triangulateboundary(V2, ind2, N2, anglethreshold; deg=true, close_loop=close_loop)

        @test isa(F1n, Vector{TriangleFace{Int}})
        @test length(F1n) == 6
        @test length(F2n) == 5
        @test F1n == F1n2
    end

    @testset "Close loop" verbose = true begin
        eps_level = 1e-6

        r = 2.0
        n = 16
        V1 = circlepoints(r, n; dir=:acw)
        for i in 1:2:n
            V1[i]/=2.0
        end
        ind1 = collect(1:length(V1))
        N1 = fill(Vec{3,Float64}(0.0, 0.0, 1.0), length(ind1))

        V2 = V1
        ind2 = ind1
        N2 = fill(Vec{3,Float64}(0.0, 0.0, -1.0), length(ind2))

        close_loop = true
        anglethreshold = 90.0

        F1n = triangulateboundary(V1, ind1, N1, anglethreshold; deg=true, close_loop=close_loop)
        F1n2 = triangulateboundary(V1, ind1, N1, anglethreshold*(pi/180); deg=false, close_loop=close_loop)
        F2n = triangulateboundary(V2, ind2, N2, anglethreshold; deg=true, close_loop=close_loop)

        @test isa(F1n, Vector{TriangleFace{Int}})
        @test length(F1n) == n/2
        @test length(F2n) == n/2
        @test F1n == F1n2
    end
end

@testset "faceinteriorpoint" verbose = true begin
    @testset "sphere outward normals" verbose = true begin
        n = 5
        r = 2.0
        F, V = geosphere(4, r) # Outward faces 
        eps_level = r ./ 100

        indFace = 1
        P_on1 = faceinteriorpoint(F, V, indFace; w=0.0) # mean of face
        P_in = faceinteriorpoint(F, V, indFace; w=0.5) # Mid-point around mean
        P_on2 = faceinteriorpoint(F, V, indFace; w=1.0) # other side

        @test isa(P_in, Point{3,Float64})
        @test isapprox(P_in, mean(V), atol=eps_level)
        @test isapprox(norm(P_on1-P_on2), 2.0*r, atol=eps_level)

        # Errors
        @test_throws Exception faceinteriorpoint(F, V, indFace; w=0.0, triSide=1) # mean of face
        @test_throws ArgumentError faceinteriorpoint(F, V, indFace; w=0.0, triSide=0)
    end

    @testset "sphere inward normals, triSide variations" verbose = true begin
        n = 5
        r = 2.0
        F, V = geosphere(4, r)
        invert_faces!(F) # invert faces so they point in
        eps_level = r ./ 100

        indFace = 1
        P_on1 = faceinteriorpoint(F, V, indFace; w=0.0, triSide=1) # mean of face
        P_in = faceinteriorpoint(F, V, indFace; w=0.5, triSide=1) # Mid-point around mean
        P_on2 = faceinteriorpoint(F, V, indFace; w=1.0, triSide=1) # other side

        @test isa(P_in, Point{3,Float64})
        @test isapprox(P_in, mean(V), atol=eps_level)
        @test isapprox(norm(P_on1-P_on2), 2.0*r, atol=eps_level)

        # Errors
        @test_throws Exception faceinteriorpoint(F, V, indFace; w=0.0, triSide=-1) # mean of face
        @test_throws ArgumentError faceinteriorpoint(F, V, indFace; w=0.0, triSide=0)
    end

    @testset "Errors" verbose = true begin
        t = range(0.0, 0.5*pi, 10)
        Vc = [Point{3,Float64}(cos(t), sin(t), 0.0) for t in t]
        n = normalizevector(Vec{3,Float64}(0.0, 0.0, 1.0)) # Extrusion direction
        F, V = extrudecurve(Vc; extent=0.25, direction=:both, n=n, close_loop=false, face_type=:tri)
        indFace = 1
        @test_throws Exception faceinteriorpoint(F, V, indFace)

        Vc = [Point{3,Float64}(x, 0.0, 0.0) for x in range(0.0, 2.0, 5)]
        n = normalizevector(Vec{3,Float64}(0.0, 0.0, 1.0)) # Extrusion direction
        F, V = extrudecurve(Vc; extent=3.0, direction=:both, n=n, close_loop=false, face_type=:tri)
        V2 = V .+ Point{3,Float64}(0.0, 2.0, 0.0) # Add point in y direction 
        F, V, _ = joingeom(F, V, F, V2)
        indFace = 1
        @test_throws Exception faceinteriorpoint(F, V, indFace)
    end
end

@testset "hexsphere" verbose = true begin
    eps_level = 1e-6
    nSmooth = 5
    r = 2.0
    f = 0.75
    pointSpacing = 0.2
    E, V = hexsphere(r, pointSpacing; f=f, nSmooth=nSmooth)
    Fb = boundaryfaces(E)
    indBoundary = elements2indices(Fb)
    @test isa(E, Vector{Hex8{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test isapprox(norm.(V[indBoundary]), fill(r, length(indBoundary)), atol=eps_level)
end

@testset "hexhemisphere" verbose = true begin
    eps_level = 1e-6
    nSmooth = 5
    r = 2.0
    f = 0.75
    pointSpacing = 0.25

    # Note the combination forces an even np below which triggers an if 
    # statement in hexhemisphere. 
    # s = f/sqrt(3.0)*2.0*r
    # boxDim = [s, s, s/2.0] 
    # np = ceil(Int, (r*π/2.0)./pointSpacing)

    E, V, F, Fb, Cb = hexhemisphere(r, pointSpacing; f=f, nSmooth=nSmooth, element_type=Hex8{Int})
    indBoundary = elements2indices(Fb[Cb .== 1])
    @test isa(E, Vector{Hex8{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test isapprox(norm.(V[indBoundary]), fill(r, length(indBoundary)), atol=eps_level)

    E, V, F, Fb, Cb = hexhemisphere(r, pointSpacing; f=f, nSmooth=nSmooth, element_type=Hex20{Int})
    indBoundary = elements2indices(Fb[Cb .== 1])
    @test isa(E, Vector{Hex20{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test isapprox(norm.(V[indBoundary]), fill(r, length(indBoundary)), atol=eps_level)
end

@testset "hexspherehollow" verbose = true begin
    eps_level = 1e-6
    rOut = 2.0
    rIn = 1.0
    pointSpacing = 0.2

    # Test error for when the inner radius is too large
    @test_throws Exception hexspherehollow(rOut, rOut, pointSpacing)
    @test_throws Exception hexspherehollow(rOut, 2.0*rOut, pointSpacing)

    # Test default behaviour 
    E, V = hexspherehollow(rOut, rIn, pointSpacing)
    Fb = boundaryfaces(E)
    indBoundary = elements2indices(Fb)
    @test isa(E, Vector{Hex8{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    rF = norm.(V[indBoundary])
    @test isapprox(minimum(rF), rIn, atol=eps_level)
    @test isapprox(maximum(rF), rOut, atol=eps_level)

    # Tests for specified number of steps
    numSteps = 5
    E, V = hexspherehollow(rOut, rIn, pointSpacing; numSteps=numSteps)
    Fb = boundaryfaces(E)
    @test length(E) == (numSteps-1)*length(Fb)/2
end

@testset "circumcircle" verbose = true begin
    eps_level = 1e-6

    # Single triangle
    V = [Point{3,Float64}(-0.5, 0.0, 0.0), Point{3,Float64}(0.5, 0.0, 0.0), Point{3,Float64}(0.0, sqrt(3.0)/2, 0.0)]
    f = TriangleFace{Int}(1, 2, 3)
    R, P = circumcircle(f, V)

    @test isapprox(R, sqrt(1/3), atol=eps_level)
    @test isapprox(P, Point{3,Float64}(0.0, sqrt(1/12), 0.0), atol=eps_level)

    # Single triangle vector of faces
    V = [Point{3,Float64}(-0.5, 0.0, 1.0), Point{3,Float64}(0.5, 0.0, 1.0), Point{3,Float64}(0.0, sqrt(3.0)/2, 1.0)]
    F = [TriangleFace{Int}(1, 2, 3)]
    R, P = circumcircle(F, V)

    @test isapprox(R[1], sqrt(1/3), atol=eps_level)
    @test isapprox(P[1], Point{3,Float64}(0.0, sqrt(1/12), 1.0), atol=eps_level)

    r = 2.0
    n = 0
    F, V = geosphere(n, r)
    R, P = circumcircle(F, V)

    @test all([isapprox(r, 1.2141239964133723, atol=eps_level) for r in R])
end

@testset "incircle" verbose = true begin
    eps_level = 1e-6

    # Single triangle
    V = [Point{3,Float64}(-0.5, 0.0, 0.0), Point{3,Float64}(0.5, 0.0, 0.0), Point{3,Float64}(0.0, sqrt(3.0)/2, 0.0)]
    f = TriangleFace{Int}(1, 2, 3)
    R, P = incircle(f, V)

    @test isapprox(R, sqrt(1/12), atol=eps_level)
    @test isapprox(P, Point{3,Float64}(0.0, sqrt(1/12), 0.0), atol=eps_level)

    # Single triangle vector of faces
    V = [Point{3,Float64}(-0.5, 0.0, 1.0), Point{3,Float64}(0.5, 0.0, 1.0), Point{3,Float64}(0.0, sqrt(3.0)/2, 1.0)]
    F = [TriangleFace{Int}(1, 2, 3)]
    R, P = incircle(F, V)

    @test isapprox(R[1], sqrt(1/12), atol=eps_level)
    @test isapprox(P[1], Point{3,Float64}(0.0, sqrt(1/12), 1.0), atol=eps_level)

    r = 2.0
    n = 0
    F, V = geosphere(n, r)
    R, P = incircle(F, V)

    @test all([isapprox(r, 0.6070619982066864, atol=eps_level) for r in R])
end

@testset "meshplot!" verbose = true begin
    # Example mesh
    r = 1.0 # radius
    n1 = 0 # Number of refinement iterations
    F1, V1 = geosphere(n1, r)
    E1 = meshedges(F1)
    F2, V2 = quadsphere(r, r/10.0)
    F12 = [F1; [f .+ length(V1) for f in F2]]
    V12 = [V1; V2]

    #Visualize mesh
    fig = Figure(size=(1600, 800))
    ax1 = AxisGeom(fig[1, 1], title="Visualised mesh")

    # Faces (triangles)    
    hp1 = meshplot!(ax1, F1, V1; strokewidth=2)
    @test typeof(hp1) == Poly{Tuple{GeometryBasics.Mesh{3,Float64,TriangleFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{TriangleFace{Int64}}}}}

    # Faces (quads)    
    hp1 = meshplot!(ax1, F2, V2; strokewidth=2)
    @test typeof(hp1) == Poly{Tuple{GeometryBasics.Mesh{3,Float64,QuadFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{QuadFace{Int64}}}}}

    # Single face    
    hp1 = meshplot!(ax1, F1[1], V1; strokewidth=2)
    @test typeof(hp1) == Poly{Tuple{GeometryBasics.Mesh{3,Float64,TriangleFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{TriangleFace{Int64}}}}}

    # Mixed mesh
    hp1 = meshplot!(ax1, F12, V12; strokewidth=2)
    @test typeof(hp1) == Poly{Tuple{GeometryBasics.Mesh{3,Float64,NgonFace{M,Int64} where M,(:position,),Tuple{Vector{Point{3,Float64}}},Vector{NgonFace{M,Int64} where M}}}}

    # GeometryBasics.Mesh     
    hp1 = meshplot!(ax1, GeometryBasics.Mesh(V1, F1); strokewidth=2)
    @test typeof(hp1) == Poly{Tuple{GeometryBasics.Mesh{3,Float64,TriangleFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{TriangleFace{Int64}}}}}

    # Ngonfaces    
    E = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8)]
    V = [Point{3,Float64}(-1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, -1.0, 1.0),
        Point{3,Float64}(-1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, -1.0, 1.0),
    ]
    E_hex20, V_hex20 = hex8_hex20(E, V)
    F = element2faces(E_hex20)
    hp1 = meshplot!(ax1, F1, V1)
    @test typeof(hp1) == Poly{Tuple{GeometryBasics.Mesh{3,Float64,TriangleFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{TriangleFace{Int64}}}}}

    # Error for edges
    @test_throws Exception meshplot!(ax1, E1, V1; strokewidth=2)
end

@testset "edgeplot!" verbose = true begin
    # Example mesh
    r = 1.0 # radius
    n1 = 0 # Number of refinement iterations
    F1, V1 = geosphere(n1, r)
    E1 = meshedges(F1)

    #Visualize mesh
    fig = Figure(size=(800, 800))
    ax1 = AxisGeom(fig[1, 1], title="Visualised mesh")

    # Edges     
    hp1 = edgeplot!(ax1, E1, V1; linewidth=2)
    @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}

    # Single edge     
    hp1 = edgeplot!(ax1, E1[1], V1; linewidth=2)
    @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}

    # Faces     
    hp1 = edgeplot!(ax1, F1, V1; linewidth=2)
    @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,TriangleFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{TriangleFace{Int64}}}}}

    # GeometryBasics.Mesh     
    hp1 = edgeplot!(ax1, GeometryBasics.Mesh(V1, E1); linewidth=2)
    @test typeof(hp1) == Wireframe{Tuple{GeometryBasics.Mesh{3,Float64,LineFace{Int64},(:position,),Tuple{Vector{Point{3,Float64}}},Vector{LineFace{Int64}}}}}
end

@testset "AxisGeom" verbose = true begin
    fig = Figure(size=(800, 800))
    ax1 = AxisGeom(fig[1, 1]; title="Title")
    @test typeof(ax1) == Axis3
end

@testset "_getFaceLoop" verbose = true begin
    n = 6
    F, V = pizza(1.0, n)
    faceSet = [3, 5, 2, 1, 4, 6]
    i = n+1
    faceSetOrdered = Comodo._getFaceLoop(i, faceSet, F)
    @test faceSetOrdered == [3, 4, 5, 6, 1, 2]
end

@testset "meshdual" verbose = true begin
    @testset "single face n-gon" verbose = true begin
        for n = 3:6
            V = circlepoints(1.0, n; dir=:acw)
            F = [NgonFace{n,Int}(1:n)]
            F_dual, V_dual = meshdual(F, V)
            @test length(F_dual) == n # Same as vertices
            @test all(length.(F_dual) .== 4) # All quads
        end
    end

    @testset "n-sliced pizza" verbose = true begin
        for n = 4:7
            F, V = pizza(1.0, n)
            F_dual, V_dual = meshdual(F, V)
            @test length(F_dual) == n+1
            @test length.(F_dual) == [fill(5, n); n]
        end
    end

    @testset "cube" verbose = true begin
        F, V = cube(√3)
        F_dual, V_dual = meshdual(F, V)
        @test length(F_dual) == 8 # Octahedron
        @test all(length.(F_dual) .== 3) # All triangles
    end

    @testset "icosahedron" verbose = true begin
        F, V = icosahedron(√3)
        F_dual, V_dual = meshdual(F, V)
        @test length(F_dual) == 12 # dodecahedron
        @test all(length.(F_dual) .== 5) # All pentagons
    end

    @testset "dodecahedron" verbose = true begin
        F, V = dodecahedron(√3)
        F_dual, V_dual = meshdual(F, V)
        @test length(F_dual) == 20 # icosahedron
        @test all(length.(F_dual) .== 3) # All triangles
    end

    @testset "geosphere" verbose = true begin
        n = 2
        F, V = geosphere(n, 1.0)
        F_dual, V_dual = meshdual(F, V)

        L = length.(F_dual)
        @test length(F_dual) == length(V)
        @test count(x->x==5, L) == 12
        @test count(x->x==6, L) == length(V) - 12
    end
end

@testset "delaunay2D" verbose = true begin
    w = 1.0
    pointSpacing = 0.5
    V = squarepoints(w, pointSpacing)

    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation

    @test isa(Fd, Vector{TriangleFace{Int}})
    @test isa(Vd, typeof(V))
    @test length(Fd) == 6
    @test length(Vd) == length(V) # No additional points
end

@testset "erodeboundary!" verbose = true begin
    w = 1.0
    _, V = square(w)
    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation
    Fd_ori = deepcopy(Fd)

    # Compute alpha complex
    α = pointspacingmax(V)
    method = :circumcircle
    erodeboundary!(Fd, Vd, α; method=method)
    @test length(Fd) == length(Fd_ori) # Should leave square mesh unchanged

    method = :edgelength
    erodeboundary!(Fd, Vd, α; method=method)
    @test length(Fd) == length(Fd_ori) # Should leave square mesh unchanged

    V = [Point{3,Float64}(0.0, 0.0, 0.0),
        Point{3,Float64}(1/3, 0.0, 0.0),
        Point{3,Float64}(2/3, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 1/3, 0.0),
        Point{3,Float64}(2/3, 1/3, 0.0),
        Point{3,Float64}(2/3, 2/3, 0.0),
        Point{3,Float64}(1.0, 2/3, 0.0),
        Point{3,Float64}(1.0, 1.0, 0.0),
        Point{3,Float64}(2/3, 1.0, 0.0),
        Point{3,Float64}(1/3, 1.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 2/3, 0.0),
        Point{3,Float64}(0.0, 1/3, 0.0),
    ]

    V = subcurve(V, 4; close_loop=true)
    np = length(V)
    α = 1.01*pointspacingmax(V; close_loop=true)
    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation

    method = :edgelength
    erodeboundary!(Fd, Vd, α; method=method)
    Eb = boundaryedges(Fd)
    indBoundary = elements2indices(Eb)
    @test length(indBoundary) == np # Should retrieve original curve boundary

    #Test errors 
    @test_throws Exception erodeboundary!(Fd, Vd, α; method=:wrong)
end

@testset "erodetriangulation!" verbose = true begin
    w = 1.0
    _, V = square(w)
    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation
    Fd_ori = deepcopy(Fd)

    # Compute alpha complex
    α = pointspacingmax(V)
    method = :circumcircle
    erodetriangulation!(Fd, Vd, α; method=method, domain=:full)
    @test length(Fd) == length(Fd_ori) # Should leave square mesh unchanged

    method = :edgelength
    erodetriangulation!(Fd, Vd, α; method=method, domain=:boundary)
    @test length(Fd) == length(Fd_ori) # Should leave square mesh unchanged

    method = :edgelength
    erodetriangulation!(Fd, Vd, α; method=method, domain=:full)
    @test length(Fd) == 0 # Should remove all using max edge length

    # Test ring
    pointSpacing = 0.2
    r1 = 1.0
    r2 = r1-(pointSpacing/sqrt(3))
    n = ceil(Int, ((2*pi)*r1) ./ pointSpacing)
    V = circlepoints(r1, n)
    V2 = [v*(r2/r1) for v in V]
    Q = RotXYZ(0.0, 0.0, (2*pi/n)/2)
    V2 = [Point{3,Float64}(Q*v) for v ∈ V2]
    append!(V, V2)
    np = length(V)
    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation
    nf = length(Fd)

    α = pointspacingmax(V)
    method = :edgelength
    erodetriangulation!(Fd, Vd, α; method=method, domain=:boundary)
    @test length(Fd) == nf # Boundary based erosion should remove nothing now

    erodetriangulation!(Fd, Vd, α; method=method, domain=:full)
    @test length(Fd) == 2*n # Full erosion should remove interior

    Eb = boundaryedges(Fd)
    indBoundary = elements2indices(Eb)
    @test length(indBoundary) == np # Should retrieve original curve boundary

    #Test errors     
    @test_throws Exception erodetriangulation!(Fd, Vd, α; domain=:wrong)
    @test_throws Exception erodetriangulation!(Fd, Vd, α; domain=:full, method=:wrong)
end

@testset "simplicialcomplex" verbose = true begin
    eps_level = 1e-6

    # Square
    w = 1.0
    _, V = square(w)
    Fd, Vd, _ = delaunay2D(V) # Contruct Delaunay triangulation    
    α = pointspacingmax(Vd)

    method = :circumcircle
    domain = :full
    F, V = simplicialcomplex(V, α; method=method, domain=domain)
    @test length(F) == length(Fd) # should return normal Delaunay

    w = 1.0
    _, V = square(w)
    Fd, Vd, _ = delaunay2D(V) # Contruct Delaunay triangulation    
    α = pointspacingmax(Vd)

    method = :edgelength
    domain = :full
    F, V = simplicialcomplex(V, α; method=method, domain=domain)
    @test length(F) == 0 # should return empty set 

    w = 1.0
    _, V = square(w)
    Fd, Vd, _ = delaunay2D(V) # Contruct Delaunay triangulation    
    α = Inf
    F, V = simplicialcomplex(V, α; method=method, domain=domain)
    @test length(F) == length(Fd) # should return Delaunay triangulation

    # Test ring
    pointSpacing = 0.2
    r1 = 1.0
    r2 = r1-(pointSpacing/sqrt(3))
    n = ceil(Int, ((2*pi)*r1) ./ pointSpacing)
    V = circlepoints(r1, n)
    V2 = [v*(r2/r1) for v in V]
    Q = RotXYZ(0.0, 0.0, (2*pi/n)/2)
    V2 = [Point{3,Float64}(Q*v) for v ∈ V2]
    append!(V, V2)

    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation

    α = pointspacingmax(V)
    method = :edgelength
    domain = :full
    F, V = simplicialcomplex(V, α; method=method, domain=domain)
    @test length(F) == 2*n # should produce 2 faces per outer boundary point if ring is tesselated properly

    # Test ring
    pointSpacing = 0.2
    r1 = 1.0
    r2 = r1-(pointSpacing/sqrt(3))
    n = ceil(Int, ((2*pi)*r1) ./ pointSpacing)
    V = circlepoints(r1, n)
    V2 = [v*(r2/r1) for v in V]
    Q = RotXYZ(0.0, 0.0, (2*pi/n)/2)
    V2 = [Point{3,Float64}(Q*v) for v ∈ V2]
    append!(V, V2)

    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation

    α = pointspacingmax(V)
    method = :circumcircle
    domain = :full
    F, V = simplicialcomplex(V, α; method=method, domain=domain)
    @test length(F) == 2*n # should produce 2 faces per outer boundary point if ring is tesselated properly

    #Test errors     
    @test_throws Exception simplicialcomplex!(Fd, Vd, α; domain=:wrong)
end

@testset "alphacomplex" verbose = true begin
    eps_level = 1e-6

    # Square
    w = 1.0
    _, V = square(w)
    Fd, Vd, _ = delaunay2D(V) # Contruct Delaunay triangulation    
    α = pointspacingmax(Vd)

    F, V = alphacomplex(V, α)
    @test length(F) == length(Fd) # should return normal Delaunay

    # Test ring
    pointSpacing = 0.2
    r1 = 1.0
    r2 = r1-(pointSpacing/sqrt(3))
    n = ceil(Int, ((2*pi)*r1) ./ pointSpacing)
    V = circlepoints(r1, n)
    V2 = [v*(r2/r1) for v in V]
    Q = RotXYZ(0.0, 0.0, (2*pi/n)/2)
    V2 = [Point{3,Float64}(Q*v) for v ∈ V2]
    append!(V, V2)

    Fd, Vd = delaunay2D(V) # Contruct Delaunay triangulation
    nf = length(Fd)

    α = pointspacingmax(V)
    F, V = alphacomplex(V, α)
    @test length(F) == nf # should produce Delaunay as interior is not removed

    F, V = alphacomplex(V, 0.0)
    @test isempty(F)
end

@testset "indices_faces_at_boundary_edges" verbose = true begin
    eps_level = 1e-6

    # Square
    w = 1.0
    f, V = square(w)
    F = quad2tri([f], V)
    ind = indices_faces_at_boundary_edges(F)
    @test sort(ind) == collect(1:length(F)) # Should return all faces 

    # Test quad ring 
    pointSpacing = 0.2
    r1 = 1.0
    r2 = r1-pointSpacing
    n = ceil(Int, ((2*pi)*r1) ./ pointSpacing)
    V1 = circlepoints(r1, n)
    V2 = [v*(r2/r1) for v in V1]
    F, V = loftlinear(V1, V2; num_steps=2, close_loop=true, face_type=:quad)
    ind = indices_faces_at_boundary_edges(F)
    @test sort(ind) == collect(1:length(F)) # Should return all faces 

    nf = length(F)
    Fs, Vs = subquad(F, V, 2)
    ind = indices_faces_at_boundary_edges(Fs)
    @test length(ind) == nf*8 # 8 times previous due to 2x subquad splitting    

    # Test tri ring             
    pointSpacing = 0.5
    r1 = 1.0
    r2 = r1-pointSpacing
    n = ceil(Int, ((2*pi)*r1) ./ pointSpacing)
    V1 = circlepoints(r1, 10)
    V2 = [v*(r2/r1) for v in V1]
    F, V = loftlinear(V1, V2; num_steps=2, close_loop=true, face_type=:forwardslash)
    ind = indices_faces_at_boundary_edges(F)
    @test sort(ind) == collect(1:length(F)) # Should return all faces 

    nf = length(F)
    Fs, Vs = subtri(F, V, 2)
    ind = indices_faces_at_boundary_edges(Fs)
    @test length(ind) == nf*4 # 4 times previous due to 2x subtri splitting    
end

@testset "rectangle" verbose = true begin
    w = 1.0
    h = 2.0
    f, V = rectangle(w, h; orientation=:up)
    n = facenormal(f, V)
    @test n == Vec{3,Float64}(0.0, 0.0, 1.0)
    f, V = rectangle(w, h; orientation=:down)
    n = facenormal(f, V)
    @test n == Vec{3,Float64}(0.0, 0.0, -1.0)
    @test isa(f, QuadFace{Int})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 4
    x = [v[1] for v in V]
    y = [v[2] for v in V]
    @test minimum(x) == -w/2.0
    @test maximum(x) == w/2.0
    @test minimum(y) == -h/2.0
    @test maximum(y) == h/2.0

    @test_throws Exception rectangle(w, h; orientation=:wrong)
end

@testset "rectanglepoints" verbose = true begin
    @testset "No pointspacing" begin
        w = 1.0
        h = 2.0
        V = rectanglepoints(w, h; dir=:acw)
        @test isa(V, Vector{Point{3,Float64}})
        @test length(V) == 4
        V = rectanglepoints(w, h; dir=:cw)
        @test isa(V, Vector{Point{3,Float64}})
        @test length(V) == 4
        x = [v[1] for v in V]
        y = [v[2] for v in V]
        @test minimum(x) == -w/2.0
        @test maximum(x) == w/2.0
        @test minimum(y) == -h/2.0
        @test maximum(y) == h/2.0
        @test_throws Exception rectanglepoints(w, h; dir=:wrong)
    end
    @testset "Pointspacing" begin
        w = 1.0
        h = 2.0
        pointSpacing = 0.25
        V = rectanglepoints(w, h, pointSpacing; dir=:acw)
        @test isa(V, Vector{Point{3,Float64}})
        @test pointspacingmean(V) == pointSpacing
        V = rectanglepoints(w, h, pointSpacing; dir=:cw)
        @test isa(V, Vector{Point{3,Float64}})
        @test pointspacingmean(V) == pointSpacing
        x = [v[1] for v in V]
        y = [v[2] for v in V]
        @test minimum(x) == -w/2.0
        @test maximum(x) == w/2.0
        @test minimum(y) == -h/2.0
        @test maximum(y) == h/2.0
        @test_throws Exception rectanglepoints(w, h, pointSpacing; dir=:wrong)
    end
end

@testset "square" verbose = true begin
    eps_level = 1e-6

    w = 1.0
    f, V = square(w; orientation=:up)
    n = facenormal(f, V)
    @test n == Vec{3,Float64}(0.0, 0.0, 1.0)
    f, V = square(w; orientation=:down)
    n = facenormal(f, V)
    @test n == Vec{3,Float64}(0.0, 0.0, -1.0)
    @test isa(f, QuadFace{Int})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == 4
    x = [v[1] for v in V]
    y = [v[2] for v in V]
    @test minimum(x) == -w/2.0
    @test maximum(x) == w/2.0
    @test minimum(y) == -w/2.0
    @test maximum(y) == w/2.0

    @test_throws Exception square(w; orientation=:wrong)
end

@testset "squarepoints" verbose = true begin
    @testset "No pointspacing" begin
        w = 1.0
        V = squarepoints(w; dir=:acw)
        @test isa(V, Vector{Point{3,Float64}})
        @test length(V) == 4
        x = [v[1] for v in V]
        y = [v[2] for v in V]
        @test minimum(x) == -w/2.0
        @test maximum(x) == w/2.0
        @test minimum(y) == -w/2.0
        @test maximum(y) == w/2.0
        @test_throws Exception squarepoints(w; dir=:wrong)
    end
    @testset "Pointspacing" begin
        w = 1.0
        pointSpacing = 0.25
        V = squarepoints(w, pointSpacing; dir=:acw)
        @test isa(V, Vector{Point{3,Float64}})
        @test pointspacingmean(V) == pointSpacing
        x = [v[1] for v in V]
        y = [v[2] for v in V]
        @test minimum(x) == -w/2.0
        @test maximum(x) == w/2.0
        @test minimum(y) == -w/2.0
        @test maximum(y) == w/2.0
        @test_throws Exception squarepoints(w, pointSpacing; dir=:wrong)
    end
end

@testset "pizza" verbose = true begin
    eps_level = 1e-6
    n = 12
    r = 25.0
    F, V = pizza(r, n; dir=:acw)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test length(F) == n
    @test length(V) == n+1
    @test all(isapprox.(norm.(V[1:(end-1)]), r, atol=eps_level))
    @test_throws Exception F, V = pizza(r, 2; dir=:acw)
end

@testset "barycoord" verbose = true begin
    eps_level = 1e-6

    # Test standard version 
    f, vf = equilateraltriangle(2.0) # Single equilateral triangle domain    
    p = Point{3,Float64}(0.0, 0.0, 0.0)
    λ₁ = barycoord(vf, p, 1)
    λ₂ = barycoord(vf, p, 2)
    λ₃ = barycoord(vf, p, 3)
    @test isapprox(λ₁, 1/3, atol=eps_level)
    @test isapprox(λ₂, 1/3, atol=eps_level)
    @test isapprox(λ₃, 1/3, atol=eps_level)

    p = vf[1]
    λ₁ = barycoord(vf, p, 1)
    λ₂ = barycoord(vf, p, 2)
    λ₃ = barycoord(vf, p, 3)
    @test isapprox(λ₁, 1.0, atol=eps_level)
    @test isapprox(λ₂, 0.0, atol=eps_level)
    @test isapprox(λ₃, 0.0, atol=eps_level)

    # Test version where a and n are provided
    p = Point{3,Float64}(0.0, 0.0, 0.0)
    c = edgecrossproduct(vf)
    a = norm(c) # Area
    n = c/norm(c) # Normal vector     
    λ₁ = barycoord(vf, p, 1, a, n)
    λ₂ = barycoord(vf, p, 2, a, n)
    λ₃ = barycoord(vf, p, 3, a, n)
    @test isapprox(λ₁, 1/3, atol=eps_level)
    @test isapprox(λ₂, 1/3, atol=eps_level)
    @test isapprox(λ₃, 1/3, atol=eps_level)
end

@testset "cart2bary" verbose = true begin

    eps_level = 1e-6
    @testset "2D" begin
        f, V = equilateraltriangle(2.0) # Single equilateral triangle domain
        Fn, Vn = subtri([f], V, 1) # Split once into 4 triangles 
        f = convert(TriangleFace{Int}, Fn[1]) # Keep first (middle) triangle
        f, V, _ = remove_unused_vertices(f, Vn) # Create clean point set of just the triangle
        _, PG = subtri(Fn, Vn, 2) # Create test point set by refining further

        L = Vector{Point{3,Float64}}(undef, length(PG))
        for (i, p) in enumerate(PG)
            L[i] = cart2bary(f, V, p)
        end
        @test all(isapprox.(sum.(L), 1.0, atol=eps_level))
        @test all(isapprox(L, Point{3,Float64}[[1.0, -1.0, 1.0], [1.0, 1.0, -1.0], [-1.0, 1.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [0.5, -0.5, 1.0], [1.0, 0.5, -0.5], [-0.5, 1.0, 0.5], [1.0, -0.5, 0.5], [0.5, 1.0, -0.5], [-0.5, 0.5, 1.0], [0.25, 0.5, 0.25], [0.5, -0.24999999999999994, 0.75], [0.7500000000000001, 0.5, -0.2500000000000001], [-0.25, 0.7500000000000001, 0.4999999999999999], [0.5, 0.25, 0.25], [0.7500000000000001, -0.24999999999999994, 0.49999999999999983], [0.49999999999999994, 0.7500000000000001, -0.2500000000000001], [-0.25, 0.5, 0.75], [0.25, 0.25, 0.5], [0.7500000000000001, -0.5, 0.7499999999999999], [0.7500000000000001, 0.7500000000000001, -0.5000000000000002], [-0.5, 0.7500000000000001, 0.7499999999999999], [0.7500000000000001, 0.0, 0.2499999999999999], [1.0, -0.24999999999999994, 0.24999999999999994], [0.25, 1.0, -0.25], [-0.25, 0.25, 1.0], [0.25, 0.7500000000000001, -1.1102230246251565e-16], [0.25, 0.0, 0.75], [0.7499999999999999, 0.25, 1.1102230246251565e-16], [0.0, 0.7500000000000001, 0.2499999999999999], [0.0, 0.25, 0.75], [0.7500000000000001, -0.7499999999999999, 0.9999999999999998], [1.0, 0.7500000000000001, -0.7500000000000001], [-0.7499999999999999, 0.9999999999999999, 0.7500000000000001], [0.25, -0.24999999999999994, 1.0], [1.0, 0.24999999999999997, -0.24999999999999997], [-0.25, 1.0, 0.25], [0.9999999999999999, -0.7499999999999999, 0.75], [0.7500000000000001, 1.0, -0.7500000000000001], [-0.7499999999999999, 0.7500000000000001, 0.9999999999999999]], atol=eps_level))
    end

    @testset "3D" begin
        e = Tet4{Int64}(1, 2, 3, 4)
        r = 1.0
        # Create vertices    
        a = r*sqrt(2.0)/sqrt(3.0)
        b = -r*sqrt(2.0)/3.0
        c = -r/3.0

        V=Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(-a, b, c)
        V[2] = Point{3,Float64}(a, b, c)
        V[3] = Point{3,Float64}(0.0, 0.0, r)
        V[4] = Point{3,Float64}(0.0, -2.0*b, c)

        Eq, Vq = tet2hex([e], V)
        _, PG = subhex(Eq, Vq, 1)

        L = Vector{Point{4,Float64}}(undef, length(PG))
        for (i, p) in enumerate(PG)
            L[i] = cart2bary(e, V, p)
        end
        @test all(isapprox.(sum.(L), 1.0, atol=eps_level))
        @test all(isapprox(L, Point{4,Float64}[[1.0, 5.597936585234253e-17, -0.0, -5.597936585234253e-17], [-5.597936585234253e-17, 1.0, -0.0, 0.0], [-5.5333165027086025e-18, -0.0, 1.0, 0.0], [-0.0, -0.0, -0.0, 1.0], [0.24999999999999997, 0.25, 0.25, 0.25], [0.3333333333333333, 0.33333333333333337, 0.33333333333333337, 0.0], [0.3333333333333333, 0.33333333333333337, -0.0, 0.33333333333333337], [-2.7740743431947933e-17, 0.3333333333333333, 0.33333333333333337, 0.33333333333333337], [0.33333333333333326, -5.490940270796379e-17, 0.33333333333333337, 0.33333333333333337], [0.49999999999999994, 0.5, -0.0, 0.0], [-6.657778423667503e-17, 0.49999999999999994, 0.5000000000000001, -1.1102230246251565e-16], [0.49999999999999994, -8.06586744352055e-18, 0.5000000000000001, -1.1102230246251565e-16], [0.5, 2.7989682926171265e-17, -0.0, 0.49999999999999994], [-2.7989682926171265e-17, 0.5, -0.0, 0.5], [-3.0522233866983215e-17, -2.943923360032078e-17, 0.5000000000000001, 0.4999999999999999], [0.46874999999999994, 0.1770833333333333, 0.17708333333333337, 0.17708333333333337], [0.1770833333333333, 0.4687499999999999, 0.17708333333333337, 0.17708333333333348], [0.17708333333333331, 0.17708333333333337, 0.46875000000000006, 0.17708333333333331], [0.17708333333333331, 0.17708333333333337, 0.17708333333333331, 0.46875000000000006], [0.5833333333333333, 0.20833333333333331, 0.20833333333333337, 5.551115123125783e-17], [0.35416666666666663, 0.14583333333333334, 0.14583333333333334, 0.35416666666666663], [0.5833333333333333, 0.20833333333333331, -0.0, 0.20833333333333343], [0.35416666666666663, 0.14583333333333337, 0.35416666666666663, 0.14583333333333337], [0.35416666666666663, 0.35416666666666674, 0.14583333333333334, 0.1458333333333333], [0.5833333333333333, 2.6083381057899634e-18, 0.20833333333333337, 0.20833333333333337], [0.2083333333333333, 0.5833333333333333, 0.20833333333333337, 1.1102230246251565e-16], [0.14583333333333331, 0.35416666666666663, 0.14583333333333334, 0.35416666666666674], [-1.1096297372779171e-17, 0.5833333333333333, 0.20833333333333337, 0.20833333333333337], [0.14583333333333334, 0.35416666666666674, 0.35416666666666663, 0.14583333333333326], [0.2083333333333333, 0.5833333333333333, -0.0, 0.20833333333333348], [0.20833333333333331, 0.20833333333333337, 0.5833333333333334, 0.0], [0.14583333333333334, 0.14583333333333331, 0.35416666666666663, 0.35416666666666663], [0.2083333333333333, -5.817314894901846e-17, 0.5833333333333334, 0.20833333333333348], [-1.1096297372779171e-17, 0.2083333333333333, 0.5833333333333334, 0.20833333333333337], [0.2083333333333333, 0.20833333333333331, -0.0, 0.5833333333333335], [-2.0824097803562178e-18, 0.20833333333333337, 0.20833333333333337, 0.5833333333333333], [0.2083333333333333, -2.2117598579326637e-17, 0.20833333333333337, 0.5833333333333334], [0.75, 0.25000000000000006, -0.0, -5.551115123125783e-17], [0.41666666666666663, 0.41666666666666674, 0.16666666666666669, -5.551115123125783e-17], [0.4166666666666666, 0.16666666666666666, 0.41666666666666674, 1.1102230246251565e-16], [0.75, 2.395674920441099e-17, 0.25000000000000006, -8.326672684688674e-17], [0.41666666666666663, 0.16666666666666666, -0.0, 0.41666666666666674], [0.29166666666666663, 0.2916666666666667, 0.125, 0.2916666666666667], [0.29166666666666663, 0.12499999999999999, 0.2916666666666667, 0.2916666666666667], [0.41666666666666663, -8.179646788961463e-18, 0.16666666666666669, 0.4166666666666667], [0.75, 2.395674920441099e-17, -0.0, 0.24999999999999997], [0.4166666666666666, 0.41666666666666663, -0.0, 0.16666666666666685], [0.29166666666666663, 0.2916666666666667, 0.2916666666666667, 0.125], [0.41666666666666663, 2.787590358073035e-17, 0.41666666666666674, 0.16666666666666663], [-1.5261116933491608e-17, 0.75, 0.25000000000000006, -5.551115123125783e-17], [0.16666666666666663, 0.41666666666666663, 0.41666666666666674, 0.0], [0.24999999999999992, 0.75, -0.0, 1.1102230246251565e-16], [-1.3870371715973966e-17, 0.41666666666666663, 0.16666666666666669, 0.4166666666666667], [0.125, 0.2916666666666667, 0.2916666666666667, 0.2916666666666666], [0.16666666666666666, 0.41666666666666663, -0.0, 0.41666666666666674], [-4.330593470863806e-18, 0.75, -0.0, 0.25], [-4.1648195607124356e-18, 0.41666666666666674, 0.41666666666666674, 0.16666666666666652], [0.25, 1.3994841463085632e-17, 0.75, 0.0], [-3.605555036969182e-17, 0.25, 0.75, 0.0], [0.16666666666666663, 8.60084901570992e-18, 0.41666666666666674, 0.41666666666666663], [-2.2192594745558342e-17, 0.16666666666666669, 0.41666666666666674, 0.4166666666666665], [-3.605555036969182e-17, -2.943923360032078e-17, 0.75, 0.25], [5.631314270461552e-18, 0.25, -0.0, 0.75], [0.25, 3.2022616647931545e-17, -0.0, 0.75], [2.7666582513543013e-18, -1.471961680016039e-17, 0.25000000000000006, 0.75]], atol=eps_level))
    end
end

@testset "bary2cart" verbose = true begin
    eps_level = 1e-6

    @testset "2D" begin
        c = Point{3,Float64}(-2.0, pi, 5.0)
        f, V = equilateraltriangle(2.0, c) # Single equilateral triangle domain
        # Bary centric coordinates
        L = [Point{3,Float64}(1.0, 0.0, 0.0),
            Point{3,Float64}(0.0, 1.0, 0.0),
            Point{3,Float64}(0.0, 0.0, 1.0),
            Point{3,Float64}(1/3, 1/3, 1/3)]

        P = Vector{Point{3,Float64}}(undef, length(L))
        for (i, λ) in enumerate(L)
            P[i] = bary2cart(f, V, λ) # Compute Cartesian coordinates
        end
        P_true=deepcopy(V)
        push!(P_true, c)
        @test isapprox(P, P_true, atol=eps_level)
    end

    @testset "3D" begin
        e = Tet4{Int64}(1, 2, 3, 4)
        r = 1.0
        # Create vertices    
        a = r*sqrt(2.0)/sqrt(3.0)
        b = -r*sqrt(2.0)/3.0
        c = -r/3.0

        V=Vector{Point{3,Float64}}(undef, 4)
        V[1] = Point{3,Float64}(-a, b, c)
        V[2] = Point{3,Float64}(a, b, c)
        V[3] = Point{3,Float64}(0.0, 0.0, r)
        V[4] = Point{3,Float64}(0.0, -2.0*b, c)

        # Bary centric coordinates
        L = [Point{4,Float64}(1.0, 0.0, 0.0, 0.0),
            Point{4,Float64}(0.0, 1.0, 0.0, 0.0),
            Point{4,Float64}(0.0, 0.0, 1.0, 0.0),
            Point{4,Float64}(0.0, 0.0, 0.0, 1.0),
            Point{4,Float64}(1/4, 1/4, 1/4, 1/4)]

        P = Vector{Point{3,Float64}}(undef, length(L))
        for (i, λ) in enumerate(L)
            P[i] = bary2cart(e, V, λ) # Compute Cartesian coordinates
        end
        P_true=deepcopy(V)
        push!(P_true, mean(V))
        @test isapprox(P, P_true, atol=eps_level)
    end
end

@testset "intriangle" verbose = true begin
    eps_level = 1e-6

    f, vf = equilateraltriangle(2.0) # Single equilateral triangle domain    
    c = edgecrossproduct(vf)
    a = norm(c) # Area
    n = c/norm(c) # Normal vector     

    @testset "single triangle single points" begin
        p = Point{3,Float64}(0.0, 0.0, 0.0)
        @test intriangle(f, vf, p) == true
        @test intriangle(f, vf, p, a, n) == true

        p = Point{3,Float64}(5.0, 0.0, 0.0)
        @test intriangle(f, vf, p) == false
        @test intriangle(f, vf, p, a, n) == false
    end

    @testset "single triangle multiple points" begin
        P = [Point{3,Float64}(0.0, 0.0, 0.0), Point{3,Float64}(5.0, 0.0, 0.0)]
        @test intriangle(f, vf, P) == [true, false]
        @test intriangle(f, vf, P, a, n) == [true, false]
    end

    F, V = subtri([f], vf, 1)
    C = edgecrossproduct(F, V)
    A = norm.(C) # Area
    N = C/norm(C) # Normal vector     
    @testset "multiple triangles single point" begin
        p = Point{3,Float64}(0.0, 0.0, 0.0)
        @test intriangle(F, V, p) == [true, false, false, false]
        @test intriangle(F, V, p, A, N) == [true, false, false, false]

        p = Point{3,Float64}(0.5, 0.0, 0.0)
        @test intriangle(F, V, p) == [false, true, false, false]
        @test intriangle(F, V, p, A, N) == [false, true, false, false]
    end
end

@testset "spacing2numsteps" verbose = true begin
    d = 5.0
    pointSpacing = 1.0

    n = spacing2numsteps(d, pointSpacing; close_loop=false)
    @test n == 6

    n = spacing2numsteps(d, pointSpacing; close_loop=true)
    @test n == 5
end

@testset "hexcylinder" verbose = true begin
    eps_level = 1e-6
    numSingleLayer = 12

    h = 40.0
    n = 0
    r = 10.0
    nh = 2
    E, V, F, Fb, Cb = hexcylinder(r, h, n; nh=nh, direction=:both)

    # Test types
    @test isa(E, Vector{Hex8{Int}})
    @test isa(V, Vector{Point{3,Float64}})
    @test isa(F, Vector{QuadFace{Int}})
    @test isa(Fb, Vector{QuadFace{Int}})
    @test isa(Cb, Vector{Int})

    # Test number in single layer since nh=2
    @test length(E) == numSingleLayer

    # Check radii and z-levels 
    function get_rz(Fb, V, Cb)
        indNodesSide = elements2indices(Fb[Cb .== 0])
        indNodesBottom = elements2indices(Fb[Cb .== 1])
        indNodesTop = elements2indices(Fb[Cb .== 2])
        rSet = Vector{Float64}(undef, length(indNodesSide))
        for (i, v) in enumerate(V[indNodesSide])
            rSet[i] = sqrt(v[1] .^ 2+v[2] .^ 2)
        end

        zSetTop = Vector{Float64}(undef, length(indNodesTop))
        for (i, v) in enumerate(V[indNodesTop])
            zSetTop[i] = v[3]
        end

        zSetBottom = Vector{Float64}(undef, length(indNodesBottom))
        for (i, v) in enumerate(V[indNodesBottom])
            zSetBottom[i] = v[3]
        end
        return rSet, zSetTop, zSetBottom
    end

    rSet, zSetTop, zSetBottom = get_rz(Fb, V, Cb)
    @test all(isapprox.(rSet, r, atol=eps_level))
    @test all(isapprox.(zSetTop, h/2.0, atol=eps_level))
    @test all(isapprox.(zSetBottom, -h/2.0, atol=eps_level))

    E, V, F, Fb, Cb = hexcylinder(r, h, n; nh=nh, direction=:negative)
    rSet, zSetTop, zSetBottom = get_rz(Fb, V, Cb)
    @test all(isapprox.(rSet, r, atol=eps_level))
    @test all(isapprox.(zSetTop, 0.0, atol=eps_level))
    @test all(isapprox.(zSetBottom, -h, atol=eps_level))

    E, V, F, Fb, Cb = hexcylinder(r, h, n; nh=nh, direction=:positive)
    rSet, zSetTop, zSetBottom = get_rz(Fb, V, Cb)
    @test all(isapprox.(rSet, r, atol=eps_level))
    @test all(isapprox.(zSetTop, h, atol=eps_level))
    @test all(isapprox.(zSetBottom, 0.0, atol=eps_level))

    # Check layer adding with increasing nh
    h = 40.0
    n = 0
    r = 10.0
    for nh = 2:5
        E, V, F, Fb, Cb = hexcylinder(r, h, n; nh=nh, direction=:both)
        @test length(E) == numSingleLayer*(nh-1)
    end

    # Automatic number of steps 
    h = 40.0
    n = 0
    r = 10.0
    nh = 0
    E, V, F, Fb, Cb = hexcylinder(r, h, n; nh=nh, direction=:both)
    pointSpacing = pointspacingmax(F, V)
    nh = spacing2numsteps(h, pointSpacing; close_loop=false)
    @test length(E) == numSingleLayer*(nh-1)

    # Check errors
    @test_throws Exception hexcylinder(r, h, n; nh=-1, direction=:both)
    @test_throws Exception hexcylinder(r, h, n; nh=nh, direction=:wrong)
end

@testset "equilateraltriangle" verbose = true begin
    eps_level = 1e-6

    s = 2.5 # Size (= width = edge length)
    c = Point{3,Float64}(0.0, 0.0, 0.0) # Centre
    f, V = equilateraltriangle(s, c)
    L = edgelengths(f, V) # Edge lengths should be s 
    @test all(isapprox.(L, s, atol=eps_level)) # Check size based on edge lengths
    @test isapprox(mean(V), c, atol=eps_level) # Check mean is at desired centre
end

@testset "hermiteSegment" verbose = true begin
    eps_level = 1e-6
    n = 25
    p1 = Point{3,Float64}(0.0, 0.0, 0.0)
    v1 = Point{3,Float64}(0.0, 1.0, 0.0)
    p2 = Point{3,Float64}(1.0, 1.0, 0.0)
    v2 = Point{3,Float64}(1.0, 0.0, 0.0)
    V = hermiteSegment(n, p1, v1, p2, v2)
    @test isa(V, Vector{Point{3,Float64}})
    @test length(V) == n
    @test isapprox(V[1], p1, atol=eps_level)
    @test isapprox(V[end], p2, atol=eps_level)
end

@testset "polycentroid" verbose = true begin
    eps_level = 1e-6
    V = circlepoints(1.0, 4)
    V2 = collect(range(V[end], V[1], 10))
    append!(V, V2[2:(end-1)])
    C_true = Point{3,Float64}(2.1, 3.4, -5.7) #randn(eltype(V))
    V .+= C_true # Shift coordinates to desired centre 

    C = polycentroid(V)

    @test isapprox(C, C_true, atol=eps_level)
end

@testset "facecentroid" verbose = true begin
    eps_level = 1e-6

    @testset "single triangle" begin
        V = [Point{3,Float64}(-1.0, 0.0, 0.0),
            Point{3,Float64}(1.0, 0.0, 0.0),
            Point{3,Float64}(0.0, sqrt(3), 0.0)]
        f = TriangleFace{Int}(1, 2, 3)
        C = facecentroid(f, V)
        @test isapprox(C, [0.0, sqrt(3)/3, 0.0], atol=eps_level)
    end

    @testset "single ngon" begin
        V = circlepoints(1.0, 3)
        V2 = collect(range(V[end], V[1], 6))
        append!(V, V2[2:(end-1)])
        f = NgonFace{7,Int}(collect(1:7))
        C_true = Point{3,Float64}(2.1, 3.4, -5.7) #randn(eltype(V))
        V .+= C_true # Shift coordinates to desired centre 

        C = facecentroid(f, V)
        @test isapprox(C, C_true, atol=eps_level)

        C = facecentroid([f], V)
        @test isapprox(C[1], C_true, atol=eps_level)
    end

    @testset "Vector of mixed faces" begin
        r = 1.0
        Fs, Vs = geosphere(2, r)
        F, V = meshdual(Fs, Vs)
        C = facecentroid(F, V)
        ind = round.(Int, range(1, length(F), 6))
        @test isapprox(C[ind], Point{3,Float64}[[0.0, -0.5123909857915725, -0.8290660305398287], [-0.2996853941983697, 0.7845865479432427, 0.48490115374487275], [4.941889791345783e-18, -0.8297900882404469, -0.4991867786538794], [0.14743134826808835, -0.9209076724773484, 0.26063784614888935], [-0.2395649927161991, 0.4268938119751904, 0.838788005376097], [-0.690728697362865, 0.14805930801323208, -0.6664588046913896]], atol=eps_level)
    end
end


@testset "curve2edges" verbose = true begin
    ind = [1, 2, 3, 4]
    E = curve2edges(ind)
    @test E == LineFace{Int64}[LineFace{Int64}(1, 2), LineFace{Int64}(2, 3), LineFace{Int64}(3, 4)]

    E = curve2edges(ind; close_loop=true)
    @test E == LineFace{Int64}[LineFace{Int64}(1, 2), LineFace{Int64}(2, 3), LineFace{Int64}(3, 4), LineFace{Int64}(4, 1)]
end

@testset "subtri_dual" verbose = true begin
    @testset "Closed surface (Icosahedron)" begin
        # Closed surface (Icosahedron)
        r = 2.0
        F, V = platonicsolid(4, r)
        E = meshedges(F; unique_only=true)

        split_boundary = false
        smooth = false
        constrain_boundary = false
        n = 1
        F_tri, V_tri = subtri_dual(F, V, n; smooth=smooth, split_boundary=split_boundary, constrain_boundary=constrain_boundary)

        @test length(F_tri) == 2*length(E) # Each edge spawns two faces for closed surface 
        @test V_tri[1:length(V)] == V # Test non-smoothing 

        split_boundary = false
        smooth = true
        constrain_boundary = false
        n = 2
        F_tri, V_tri = subtri_dual(F, V, n; smooth=smooth, split_boundary=split_boundary, constrain_boundary=constrain_boundary)

        @test length(F_tri) == length(F)*9 # Refining twice is like splitting faces into 9-sub faces

        # Test for non-refinement with n=0
        F_tri, V_tri = subtri_dual(F, V, 0; smooth=smooth, split_boundary=split_boundary, constrain_boundary=constrain_boundary)
        @test F_tri == F
    end

    @testset "Non-closed surface (disc)" verbose = true begin
        # Open disc 
        r = 1.0 # Radius
        n1 = 0
        F, V = tridisc(r, n1)
        E = meshedges(F; unique_only=true)
        Eb = boundaryedges(F)
        indBoundary = unique(reduce(vcat, Eb))

        # Test single split step and constraining 
        split_boundary = false
        smooth = false
        constrain_boundary = false
        n = 1
        F_tri, V_tri = subtri_dual(F, V, n; smooth=smooth, split_boundary=split_boundary, constrain_boundary=constrain_boundary)
        @test length(F_tri) == 2*length(E) - length(Eb) # Each edge spawns two faces but boundary edges only 1
        @test V_tri[1:length(V)] == V # Test non-smoothing 

        # Test double splitting and smoothing 
        split_boundary = false
        smooth = true
        constrain_boundary = true
        n = 2
        F_tri, V_tri = subtri_dual(F, V, n; smooth=smooth, split_boundary=split_boundary, constrain_boundary=constrain_boundary)
        @test length(F_tri) == length(F)*9 # Refining twice is like splitting faces into 9-sub faces
        @test V_tri[indBoundary] == V[indBoundary] # Test non-smoothing at boundary

        # Testing boundary splitting 
        split_boundary = true
        smooth = true
        constrain_boundary = false
        n = 1
        F_tri, V_tri = subtri_dual(F, V, n; smooth=smooth, split_boundary=split_boundary, constrain_boundary=constrain_boundary)
        @test length(F_tri) == 2*length(E) # Each edge spawns two faces now as edges are split
    end
end

@testset "subtri_dual_local" verbose = true begin
    @testset "Closed surface (Sphere)" begin
        r = 10.0 # Sphere radius
        n = 3 # Refinement steps
        F, V = geosphere(n, r)
        B = [mean(V[f])[1] < -r/2.0 for f in F]

        F_tri, V_tri = subtri_dual_local(F, V, B; smooth=true)

        E = meshedges(F[B]; unique_only=true)
        Eb = boundaryedges(F[B])
        @test length(F_tri) == length(F[.!B]) + 2*length(E) - length(Eb)# Each edge spawns two faces for closed surface 

        F_tri, V_tri = subtri_dual_local(F, V, B; smooth=false)
        @test V_tri[1:length(V)] == V # Test non-smoothing for input points 
    end

    @testset "Non-closed surface (disc)" verbose = true begin
        r = 160.0 # Radius
        n = 3
        F, V = tridisc(r, n)
        d = 100.0
        B = [norm(mean(V[f]))<d for f in F]
        F_tri, V_tri = subtri_dual_local(F, V, B; smooth=false)

        E = meshedges(F[B]; unique_only=true)
        Eb = boundaryedges(F[B])
        @test length(F_tri) == length(F[.!B]) + 2*length(E) - length(Eb)# Each edge spawns two faces for closed surface 
        @test V_tri[1:length(V)] == V # Test non-smoothing for input points
    end
end

@testset "rhombicdodecahedron2hex" verbose = true begin
    w = 1.0
    n = (2, 2, 3)
    E, V = rhombicdodecahedronfoam(w, n; merge=false, orientation=:align)
    Eh, Vh = rhombicdodecahedron2hex(E, V)

    @test Eh isa Vector{Hex8{Int}}
    @test length(Eh) == length(E)*4 # 4 hex elements per rhombicdodecahedron
end

@testset "surface_centroid" verbose = true begin
    eps_level = 1e-6

    r = 10.0 # radius
    n = 1 # Number of refinement iterations
    F1, V1 = geosphere(n, r)
    VC_true = Point{3,Float64}(2.0, 3.0, 4.0)
    V1 = [v + VC_true for v in V1]
    V1C = surface_centroid(F1, V1)
    @test isapprox(V1C, VC_true, atol=eps_level)
end

@testset "hexahedronElement" verbose = true begin
    s = 2.5
    e, V = hexahedronElement(s)
    @test isa(e, Hex8)
    @test length(V) == 8
    @test minimum([v[1] for v in V]) == -s/2.0
    @test maximum([v[1] for v in V]) == s/2.0
end

@testset "hex2tet" verbose = true begin
    e, V = hexahedronElement(2.0)
    E = [e]

    for meshType in [1, 2]
        E_tet = hex2tet(e, meshType)
        @test length(E_tet) == 5
    end

    for meshType in 3:14
        E_tet = hex2tet(e, meshType)
        @test length(E_tet) == 6
    end

    E_tet1 = hex2tet(e, 1)
    E_tet2 = hex2tet(E, 1)
    @test E_tet1 == E_tet2

    E_tet1 = hex2tet(e, 3)
    E_tet2 = hex2tet(E, 3)
    @test E_tet1 == E_tet2

    Es, Vs = subhex(E, V, 1)
    meshType = [1, 1, 2, 2, 3, 4, 5, 14]
    numElementsMeshType = [m>2 ? 6 : 5 for m in meshType]

    E_tet = hex2tet(E, meshType)
    @test length(E_tet) == sum(numElementsMeshType)
end

@testset "triplyperiodicminimal" verbose = true begin
    for tpms_type in (:P, :D, :D2, :N, :G, :IWP, :FRD, :S, :HG)
        level = 0.0
        m = triplyperiodicminimal((0.0, 0.0, 0.0), tpms_type)
        @test isa(m, Float64)
    end
end

@testset "triplyperiodicminimal_sheet" verbose = true begin
    s=0.2
    for tpms_type in (:P, :D, :D2, :N, :G, :IWP, :FRD, :S, :HG)
        level = 0.0
        m = triplyperiodicminimal_sheet((0.0, 0.0, 0.0), tpms_type, s)
        @test isa(m, Float64)
    end
end

@testset "tpms" verbose = true begin
    tpms_type = :G
    F, V = tpms(tpms_type; x=range(0, 2*pi, 50), cap=true, side=:positive)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})

    F, V = tpms(tpms_type; x=range(0, 2*pi, 50), cap=true, side=:negative)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})

    F, V = tpms(tpms_type; x=collect(range(0, 2*pi, 50)), cap=true, side=:negative)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
end

@testset "tpms_sheet" verbose = true begin
    tpms_type = :G
    s = 0.25
    F, V = tpms_sheet(tpms_type, s; x=range(0, 2*pi, 50), cap=true, side=:positive)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})

    F, V = tpms_sheet(tpms_type, s; x=collect(range(0, 2*pi, 50)), cap=true, side=:negative)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isa(V, Vector{Point{3,Float64}})
end

@testset "pointsvd" verbose = true begin
    eps_level = 1e-6

    F, V = geosphere(2, 1.0)
    V_mean = Point{3,Float64}(5.0, 2.0, 3.0)
    V = [Point{3,Float64}(4.0*v[1], 2.0*v[2], 0.75*v[3]) for v in V]
    Q = RotXYZ(0.25*π, -0.25*π, 0.25*pi) # Define a rotation tensor using Euler angles
    V = [Point{3,Float64}(Q*v) for v ∈ V] # Rotate the coordinates
    V .+= V_mean # Shift to desired mean

    SVD = pointsvd(V)
    R = SVD.V

    @test isa(SVD, LinearAlgebra.SVD{Float64,Float64,Matrix{Float64},Vector{Float64}})
    @test isapprox(Q[:, 1], R[:, 1], atol=eps_level) || isapprox(Q[:, 1], -R[:, 1], atol=eps_level)
    @test isapprox(Q[:, 2], R[:, 2], atol=eps_level) || isapprox(Q[:, 2], -R[:, 2], atol=eps_level)
end

@testset "basisGramSchmidt" verbose = true begin
    eps_level = 1e-6

    Rz = RotXYZ(0.0, 0.0, 0.25*π)
    Rx = RotXYZ(-0.25*π, 0.0, 0.0)
    u = Rz*Vec{3,Float64}(1.5, 0.0, 0.0)
    v = Vec{3,Float64}(0.0, 2.0, 0.0)
    w = Rx*Vec{3,Float64}(0.0, 0.0, 2.5)
    A = [u, v, w]

    E = basisGramSchmidt(A)
    basisGramSchmidt!(A)
    @test E == A
    @test isapprox(dot(E[1], E[2]), 0.0, atol=eps_level)
    @test isapprox(dot(E[2], E[3]), 0.0, atol=eps_level)
    @test isapprox(dot(E[1], E[3]), 0.0, atol=eps_level)
    @test_throws ArgumentError basisGramSchmidt(rand(Point{3,Float64}, 4))
end

@testset "isunique" begin
    f1 = [1, 2, 3, 4, 1, 5, 6, 7, 8]
    f2 = TriangleFace{Int}(1, 2, 3)
    f3 = TriangleFace{Int}(1, 2, 2)
    f4 = QuadFace{Int}(1, 2, 2, 4)
    F5 = [TriangleFace{Int}(1, 2, 3), QuadFace{Int}(1, 2, 2, 4)]

    b1 = isunique(f1)
    b2 = isunique(f2)
    b3 = isunique(f3)
    b4 = isunique(f4)
    B5 = isunique.(F5)

    @test b1 == false
    @test b2 == true
    @test b3 == false
    @test b4 == false
    @test B5 == [true, false]
end

@testset "remove_snapped_faces!" verbose=true begin
    @testset "Triangles" begin
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(1, 2, 2), TriangleFace{Int}(3, 3, 3), TriangleFace{Int}(5, 6, 7)]
        Fc = deepcopy(F)
        indRemove = remove_snapped_faces!(F)
        @test F == [Fc[1], Fc[4]]
        @test indRemove == [2, 3]
    end

    @testset "Quads" begin
        F = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(1, 2, 2, 3), QuadFace{Int}(3, 3, 3, 3), QuadFace{Int}(5, 6, 7, 8)]
        Fc = deepcopy(F)
        indRemove = remove_snapped_faces!(F)
        @test F == [Fc[1], Fc[4]]
        @test indRemove == [2, 3]
    end

    @testset "Mixed" begin
        F = [TriangleFace{Int}(1, 2, 3), QuadFace{Int}(1, 2, 2, 3), TriangleFace{Int}(3, 3, 3), NgonFace{5,Int}(5, 6, 7, 8, 9)]
        Fc = deepcopy(F)
        indRemove = remove_snapped_faces!(F)
        @test F == [Fc[1], Fc[4]]
        @test indRemove == [2, 3]
    end
end

@testset "faceedgelattice" verbose=true begin
    @testset "Triangles" begin
        nf = 3
        F, V = geosphere(2, 1.0)
        scaleFactor = 0.5
        Fl, Vl = faceedgelattice(F, V, scaleFactor)
        @test length(Fl) == length(F)*nf
    end

    @testset "Quads" begin
        nf = 4
        F, V = quadsphere(2, 1.0)
        scaleFactor = 0.5
        Fl, Vl = faceedgelattice(F, V, scaleFactor)
        @test length(Fl) == length(F)*nf
    end

    @testset "Ngon (hexagon)" begin
        nf = 6
        F, V = hexagonmesh(1.0, (4, 4))
        scaleFactor = 0.5
        Fl, Vl = faceedgelattice(F, V, scaleFactor)
        @test length(Fl) == length(F)*nf
    end
end

@testset "subtri_centre" verbose=true begin
    F = [TriangleFace{Int}(1, 2, 3)]
    V = [Point{3,Float64}(-1.0, 0.0, 0.0),
        Point{3,Float64}(1.0, 0.0, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0)]
    Fn, Vn = subtri_centre(F, V)
    @test length(Fn) == length(F)*3
    @test Vn[4] == mean(V)

    F, V = geosphere(1, 1.0)
    Fn, Vn = subtri_centre(F, V)
    @test length(Fn) == length(F)*3

    F, V = geosphere(0, 1.0)
    n = 3
    Fn, Vn = subtri_centre(F, V, n)
    @test length(Fn) == length(F)*3^n

    # Check 
    Fn, Vn = subtri_centre(F, V, 0)
    @test Fn == F
end

@testset "removethreeconnected" verbose=true begin
    V = [Point{3,Float64}(-1.0, -0.5, 0.0),
        Point{3,Float64}(1.0, -0.5, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.0, 0.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
    ]

    F = [TriangleFace{Int}(1, 2, 4),
        TriangleFace{Int}(2, 3, 4),
        TriangleFace{Int}(3, 1, 4),
        TriangleFace{Int}(3, 2, 5),
    ]

    Fn, Vn = removethreeconnected(F, V)
    @test length(Fn) == 2
    @test length(Vn) == 4

    F, V = subtri_centre(F, V, 3)
    Fn, Vn = removethreeconnected(F, V)
    @test length(Fn) == 2
    @test length(Vn) == 4

    V = [Point{3,Float64}(-1.0, -0.5, 0.0),
        Point{3,Float64}(1.0, -0.5, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.0, 0.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
    ]

    F = [TriangleFace{Int}(1, 2, 4),
        TriangleFace{Int}(2, 3, 4),
        TriangleFace{Int}(3, 1, 4),
        TriangleFace{Int}(3, 2, 5),
    ]
    Fc = deepcopy(F)
    Vc = deepcopy(V)
    F, V = subtri_centre(F, V, 1)
    Fn, Vn = removethreeconnected(F, V; n=1)
    @test Fn == Fc
    @test Vn == Vc
end

@testset "removethreeconnected!" verbose=true begin
    V = [Point{3,Float64}(-1.0, -0.5, 0.0),
        Point{3,Float64}(1.0, -0.5, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.0, 0.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
    ]

    F = [TriangleFace{Int}(1, 2, 4),
        TriangleFace{Int}(2, 3, 4),
        TriangleFace{Int}(3, 1, 4),
        TriangleFace{Int}(3, 2, 5),
    ]

    Fn = deepcopy(F)
    Vn = deepcopy(V)
    removethreeconnected!(Fn, Vn)
    @test length(Fn) == 2
    @test length(Vn) == 4

    F, V = subtri_centre(F, V, 3)
    Fn = deepcopy(F)
    Vn = deepcopy(V)
    removethreeconnected!(Fn, Vn)
    @test length(Fn) == 2
    @test length(Vn) == 4

    V = [Point{3,Float64}(-1.0, -0.5, 0.0),
        Point{3,Float64}(1.0, -0.5, 0.0),
        Point{3,Float64}(0.0, 1.0, 0.0),
        Point{3,Float64}(0.0, 0.0, 0.0),
        Point{3,Float64}(2.0, 0.0, 0.0),
    ]

    F = [TriangleFace{Int}(1, 2, 4),
        TriangleFace{Int}(2, 3, 4),
        TriangleFace{Int}(3, 1, 4),
        TriangleFace{Int}(3, 2, 5),
    ]
    Fc = deepcopy(F)
    Vc = deepcopy(V)
    F, V = subtri_centre(F, V, 1)
    Fn = deepcopy(F)
    Vn = deepcopy(V)
    removethreeconnected!(Fn, Vn; n=1)
    @test Fn == Fc
    @test Vn == Vc
end

@testset "tri2quad_merge!" verbose=true begin
    @testset "Set of 2 triangles" begin
        V = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 2.0, 0.0),
            Point{3,Float64}(0.0, 2.0, 0.0),]
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(3, 4, 1)]

        Fq, Ft = tri2quad_merge!(F, V; angleThreshold=45.0, numSmoothSteps=5)

        @test eltype(Fq) == QuadFace{Int}
        @test eltype(Ft) == TriangleFace{Int}
        @test length(Fq) == 1
        @test length(Ft) == 0
    end

    @testset "Icosahedron" begin
        F, V = geosphere(0, 1.0)
        Fq, Ft = tri2quad_merge!(F, V; angleThreshold=45.0, numSmoothSteps=0)
        @test eltype(Fq) == QuadFace{Int}
        @test eltype(Ft) == TriangleFace{Int}

        # Too strict 
        F, V = geosphere(0, 1.0)
        Fq, Ft = tri2quad_merge!(F, V; angleThreshold=0.0, numSmoothSteps=0)
        @test isempty(Fq)
        @test Ft == F
    end
end

@testset "tri2quad_merge_split!" verbose=true begin
    @testset "Set of 2 triangles" begin
        V = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 2.0, 0.0),
            Point{3,Float64}(0.0, 2.0, 0.0),]
        F = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(3, 4, 1)]

        n = length(V)
        Fq, Vq, indInitial = tri2quad_merge_split!(F, V; angleThreshold=45.0, numSmoothSteps=5)

        @test eltype(Fq) == QuadFace{Int}
        @test length(Fq) == 4
        @test length(indInitial) == n
    end

    @testset "Icosahedron" begin
        F, V = geosphere(0, 1.0)
        n = length(V)
        Fq, Vq, indInitial = tri2quad_merge_split!(F, V; angleThreshold=45.0, numSmoothSteps=5)
        @test eltype(Fq) == QuadFace{Int}
        @test length(indInitial) == n
    end
end

@testset "tri2quad_merge_split!" verbose=true begin

    @testset "Point sets" begin
        eps_level = 1e-6
        # Define true global deformation gradient tensor
        # Stretches
        λ₁ = 2.0
        λ₂ = 0.5
        λ₃ = 1.0

        # Right stretch tensor
        U = [λ₁ 0.0 0.0;
            0.0 λ₂ 0.0;
            0.0 0.0 λ₃]

        # Rotation tensor
        Q = RotXYZ(0.25*pi, 0.0*pi, 0.25*π)

        # Deformation gradient tensor
        F = Q*U

        P1 = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 2.0, 0.0)]

        # Create deformed coordinate set
        P2 = [Point{3,Float64}(F*p) for p in P1]
        Fn = tri2def(P1, P2)
        @test isapprox(F, Fn, atol=eps_level)
    end

    @testset "Single triangle" begin
        eps_level = 1e-6
        # Define true global deformation gradient tensor
        # Stretches
        λ₁ = 2.0
        λ₂ = 0.5
        λ₃ = 1.0

        # Right stretch tensor
        U = [λ₁ 0.0 0.0;
            0.0 λ₂ 0.0;
            0.0 0.0 λ₃]

        # Rotation tensor
        Q = RotXYZ(0.25*pi, 0.0*pi, 0.25*π)

        # Deformation gradient tensor
        F = Q*U

        P1 = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 2.0, 0.0)]

        t = TriangleFace{Int}(1, 2, 3)

        # Create deformed coordinate set
        P2 = [Point{3,Float64}(F*p) for p in P1]
        Fn = tri2def(t, P1, P2)
        @test isapprox(F, Fn, atol=eps_level)
    end

    @testset "Set of 2 triangles" begin
        eps_level = 1e-6
        # Define true global deformation gradient tensor
        # Stretches
        λ₁ = 2.0
        λ₂ = 0.5
        λ₃ = 1.0

        # Right stretch tensor
        U = [λ₁ 0.0 0.0;
            0.0 λ₂ 0.0;
            0.0 0.0 λ₃]

        # Rotation tensor
        Q = RotXYZ(0.25*pi, 0.0*pi, 0.25*π)

        # Deformation gradient tensor
        F = Q*U

        P1 = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 0.0, 0.0),
            Point{3,Float64}(2.0, 2.0, 0.0),
            Point{3,Float64}(0.0, 2.0, 0.0)]
        TRI = [TriangleFace{Int}(1, 2, 3), TriangleFace{Int}(3, 4, 1)]

        # Create deformed coordinate set
        P2 = [Point{3,Float64}(F*p) for p in P1]

        Fn_set = tri2def(TRI, P1, P2)
        for Fn in Fn_set
            @test isapprox(F, Fn, atol=eps_level)
        end
    end
end

@testset "polarDecomposition" verbose=true begin
    eps_level = 1e-6

    # Define true global deformation gradient tensor
    # Stretches
    λ₁ = 2.0
    λ₂ = 0.5
    λ₃ = 1.5

    # Right stretch tensor
    U = [λ₁ 0.0 0.0;
        0.0 λ₂ 0.0;
        0.0 0.0 λ₃]

    # Rotation tensor
    Q = RotXYZ(0.25*pi, 0.25*pi, 0.25*π)

    # Deformation gradient tensor
    F = Q*U

    Un, Vn, Qn, W, Σ, R = polarDecomposition(F)

    @test isapprox(U, Un, atol=eps_level)
    @test isapprox(Q, Qn, atol=eps_level)
    @test isapprox(Σ, sort(diag(U), rev=true), atol=eps_level)
end

@testset "image2voxelmesh" verbose=true begin
    # Create image for a spherical distance  
    nSteps = 11
    w = 2.0
    xr, yr, zr = ntuple(_->range(-w, w, nSteps), 3)
    I = [sqrt(x^2 + y^2 + z^2) for x in xr, y in yr, z in zr]
    d = 2.0
    voxelSelection = [i<=d for i in I] # Bool array

    voxelSize = ((2.0*w)/(nSteps-1), (2.0*w)/(nSteps-1), (2.0*w)/(nSteps-1))
    origin = Point{3,Float64}(-w, -w, -w)

    meshType = :boundaryfaces
    M, V, CM = image2voxelmesh(I, voxelSelection; meshType=meshType, voxelSize=voxelSize, origin=origin)
    @test isa(M, Vector{QuadFace{Int64}})
    @test isa(V, Vector{Point{3,Float64}})
    @test isa(CM, Vector{eltype(I)})

    meshType = :faces
    M, V, CM = image2voxelmesh(I, voxelSelection; meshType=meshType, voxelSize=voxelSize, origin=origin)
    @test isa(M, Vector{QuadFace{Int64}})

    meshType = :elements
    M, V, CM = image2voxelmesh(I, voxelSelection; meshType=meshType, voxelSize=voxelSize, origin=origin)
    @test isa(M, Vector{Hex8{Int64}})

    # Check behaviour for empty index set
    voxelSelection = Vector{CartesianIndex{3}}()
    meshType = :elements
    M, V, CM = image2voxelmesh(I, voxelSelection; meshType=meshType, voxelSize=voxelSize, origin=origin)
    @test isempty(M)
    @test isempty(V)
    @test isempty(CM)

    meshType = :faces
    M, V, CM = image2voxelmesh(I, voxelSelection; meshType=meshType, voxelSize=voxelSize, origin=origin)
    @test isempty(M)
    @test isempty(V)
    @test isempty(CM)

    # Check errors
    @test_throws Exception M, V, CM = image2voxelmesh(I, voxelSelection; meshType=:wrong, voxelSize=voxelSize, origin=origin)
end

@testset "smoothmesh_taubin" verbose=true begin
    # Create image for a spherical distance  
    nSteps = 11
    w = 2.0
    xr, yr, zr = ntuple(_->range(-w, w, nSteps), 3)
    I = [sqrt(x^2 + y^2 + z^2) for x in xr, y in yr, z in zr]
    d = 2.0
    voxelSelection = [i<=d for i in I] # Bool array    
    voxelSize = ((2.0*w)/(nSteps-1), (2.0*w)/(nSteps-1), (2.0*w)/(nSteps-1))
    origin = Point{3,Float64}(-w, -w, -w)
    meshType = :boundaryfaces
    F, V, CM = image2voxelmesh(I, voxelSelection; meshType=meshType, voxelSize=voxelSize, origin=origin)

    N = 3
    λ = 0.631398
    μ = -0.673952

    Vn = smoothmesh_taubin(F, V, N, λ, μ)
    @test isa(Vn, Vector{Point{3,Float64}})

    # Check behaviour when n=0    
    Vn = smoothmesh_taubin(F, V, 0, λ, μ)
    @test Vn == V


    # Check behaviour for constrained smoothing 
    constrained_points = findall([v[3]<0.0 for v in V])
    Vn = smoothmesh_taubin(F, V, N, λ, μ; constrained_points=constrained_points)
    @test Vn[constrained_points] == V[constrained_points]

    # Check errors     
    @test_throws Exception smoothmesh_taubin(F, V, -3, λ, μ) # Negative number of iterations
    @test_throws Exception smoothmesh_taubin(F, V, N, 5.0, μ) # Lambda too high 
end

@testset "inmesh" verbose=true begin
    @testset "sphere" begin
        r = 1.0
        F, V = geosphere(3, r)
        P_test = [Point{3,Float64}(0.0, 0.0, 0.0), # In
            Point{3,Float64}(r/2.0, 0.0, 0.0), # In
            Point{3,Float64}(2.0*r, 0.0, 0.0), # Out 
            Point{3,Float64}(0.0, 2.0*r, 0.0), # Out
            Point{3,Float64}(0.0, 0.0, 2.0*r), # Out
            Point{3,Float64}(0.0, 0.0, r)] # On

        # Single point
        b = inmesh(F, V, P_test[1], tolEps=eps(Float64), include_on=false)
        @test b == true

        # Vector of points, include_on=false
        B = inmesh(F, V, P_test, tolEps=eps(Float64), include_on=false)
        @test B == [true, true, false, false, false, false]

        # Vector of points, include_on=true
        B = inmesh(F, V, P_test, tolEps=eps(Float64), include_on=true)
        @test B == [true, true, false, false, false, true]
    end

    @testset "torus" begin
        r1 = 3.0
        r2 = 5.0
        n1 = 16
        n2 = 51
        F, V = torus(r1, r2, n1, n2; face_type=:tri)
        P_test = [Point{3,Float64}(0.0, 0.0, 0.0), # Out (in middle hole)
            Point{3,Float64}((r2+r1)/2.0, 0.0, 0.0), # In
            Point{3,Float64}(0.0, (r2+r1)/2.0, 0.0), # In
            Point{3,Float64}(r2+r1+1.0, 0.0, 0.0), # Out
            Point{3,Float64}(0.0, r2+r1+1.0, 0.0), # Out
            V[1]] # On

        # Single point
        b = inmesh(F, V, P_test[1], tolEps=eps(Float64), include_on=false)
        @test b == false

        # Vector of points, include_on=false
        B = inmesh(F, V, P_test, tolEps=eps(Float64), include_on=false)
        @test B == [false, true, true, false, false, false]

        # Vector of points, include_on=true
        B = inmesh(F, V, P_test, tolEps=eps(Float64), include_on=true)
        @test B == [false, true, true, false, false, true]
    end
end

@testset "mesh2bool" verbose=true begin

    @testset "Object fully inside image" begin
        F, V = geosphere(2, 15.0)
        nSteps = 25
        w = 16
        xr, yr, zr = ntuple(_->range(-w, w, nSteps), 3)
        pointSpacing = pointspacingmean(F, V)
        voxelSize = ((2.0*w)/(nSteps-1), (2.0*w)/(nSteps-1), (2.0*w)/(nSteps-1))

        B = mesh2bool(F, V, xr, yr, zr; tolEps=eps(Float64))
        @test isa(B, Array{Bool,3})
        @test size(B) == (length(xr), length(yr), length(zr))
        @test B[1, 1, 1] == false
        m = round(Int, nSteps/2.0)
        @test B[m, m, m] == true
    end

    @testset "Object partially inside image, bottom" begin
        r1 = 10.0
        r2 = 5.0
        F1, V1 = geosphere(2, r1) # Big sphere 
        F2, V2 = geosphere(2, r2) # Small inner sphere 
        invert_faces!(F2) # Invert inner 
        F, V = joingeom(F1, V1, F2, V2)

        nSteps = 25
        w = r1+r1/10.0
        xr, yr, zr = ntuple(_->range(0.0, w, nSteps), 3)
        pointSpacing = pointspacingmean(F, V)
        voxelSize = (w/(nSteps-1), w/(nSteps-1), w/(nSteps-1))

        B = mesh2bool(F, V, xr, yr, zr; tolEps=eps(Float64))
        @test isa(B, Array{Bool,3})
        @test size(B) == (length(xr), length(yr), length(zr))
        @test B[1, 1, 1] == false
        m = round(Int, nSteps/2.0)
        @test B[m, m, m] == true
    end

    @testset "Object partially inside image, top" begin
        r1 = 10.0
        r2 = 5.0
        F1, V1 = geosphere(2, r1) # Big sphere 
        F2, V2 = geosphere(2, r2) # Small inner sphere 
        invert_faces!(F2) # Invert inner 
        F, V = joingeom(F1, V1, F2, V2)

        nSteps = 25
        w = r1+r1/10.0
        xr, yr, zr = ntuple(_->range(-w, 0.0nSteps), 3)
        pointSpacing = pointspacingmean(F, V)
        voxelSize = (w/(nSteps-1), w/(nSteps-1), w/(nSteps-1))

        B = mesh2bool(F, V, xr, yr, zr; tolEps=eps(Float64))
        @test isa(B, Array{Bool,3})
        @test size(B) == (length(xr), length(yr), length(zr))
        @test B[1, 1, 1] == false
        m = round(Int, nSteps/2.0)
        @test B[m, m, m] == false
    end
end

@testset "rand_oncircle" verbose=true begin
    eps_level = 1e-6
    r = 2.0 # Radius
    N = 100 # Number of points 
    P = rand_oncircle(r, N; nDim=2)
    @test isa(P, Vector{Point{2,Float64}})
    @test all(isapprox.(norm.(P), r, atol=eps_level))

    P = rand_oncircle(r, N; nDim=3)
    @test isa(P, Vector{Point{3,Float64}})
    @test all(isapprox.(norm.(P), r, atol=eps_level))

    @test_throws Exception rand_oncircle(r, N; nDim=4)
end

@testset "rand_incircle" verbose=true begin
    r = 2.0 # Radius
    N = 100 # Number of points 
    P = rand_incircle(r, N; nDim=2)
    @test isa(P, Vector{Point{2,Float64}})
    @test all(norm.(P) .< r)

    P = rand_incircle(r, N; nDim=3)
    @test isa(P, Vector{Point{3,Float64}})
    @test all(norm.(P) .< r)

    @test_throws Exception rand_incircle(r, N; nDim=4)
end

@testset "rand_onsphere" verbose=true begin
    eps_level = 1e-6
    r = 2.0 # Radius
    N = 100 # Number of points 

    p = rand_onsphere()
    @test isa(p, Point{3,Float64})
    @test isapprox(norm(p), 1.0, atol=eps_level)

    p = rand_onsphere(r)
    @test isa(p, Point{3,Float64})
    @test isapprox(norm(p), r, atol=eps_level)

    P = rand_onsphere(r, N)
    @test isa(P, Vector{Point{3,Float64}})
    @test all(isapprox.(norm.(P), r, atol=eps_level))
end

@testset "rand_insphere" verbose=true begin
    r = 2.0 # Radius
    N = 100 # Number of points 

    p = rand_insphere()
    @test isa(p, Point{3,Float64})

    p = rand_insphere(r)
    @test isa(p, Point{3,Float64})

    P = rand_insphere(r, N)
    @test isa(P, Vector{Point{3,Float64}})
    @test all(norm.(P) .< r)
end

@testset "rand_onsphere_cone" verbose=true begin
    eps_level = 1e-6
    r = 2.0 # Radius
    N = 2000 # Number of points 
    θ = π/8 # Cone half-angle

    # Pure z-direction
    n = Point{3,Float64}(0.0, 0.0, 1.0)
    P = rand_onsphere_cone(r, θ, N, n)
    @test isa(P, Vector{Point{3,Float64}})
    @test all(isapprox.(norm.(P), r, atol=eps_level))
    p = normalizevector(mean(P))
    @test isapprox(p, n, atol=0.1)

    # Rotated vector
    θn = 0.25*π
    ϕn = -0.3*π
    n = Point{3,Float64}(cos(ϕn)*sin(θn), sin(ϕn)*sin(θn), cos(θn))
    P = rand_onsphere_cone(r, θ, N, n)
    @test isa(P, Vector{Point{3,Float64}})
    @test all(isapprox.(norm.(P), r, atol=eps_level))
    p = normalizevector(mean(P))
    @test isapprox(p, n, atol=0.1)

    # Spherical
    θn_P = [acos(dot(p, n) ./ r) for p in P]
    maximum(θn_P)
    minimum(θn_P)
    @test isapprox(minimum(θn_P), 0.0, atol=0.1)
    @test isapprox(maximum(θn_P), θ, atol=0.1)
    @test all(θn_P .< θ)

    # Test θ = π which should lead to random point on sphere
    P = rand_onsphere_cone(r, π, N, n)
    @test isapprox(mean(P), Point{3,Float64}(0.0, 0.0, 0.0), atol=0.1)
end

@testset "cartesianIndexOffset" verbose=true begin
    siz = [3, 4, 5]
    d = 1
    offset = 2
    cn = cartesianIndexOffset(siz, d, offset)
    @test isa(cn, CartesianIndex)
    @test cn == CartesianIndex(offset, 0, 0)

    d = 2
    offset = 4
    cn = cartesianIndexOffset(siz, d, offset)
    @test isa(cn, CartesianIndex)
    @test cn == CartesianIndex(0, offset, 0)

    d = 3
    offset = -3
    cn = cartesianIndexOffset(siz, d, offset)
    @test isa(cn, CartesianIndex)
    @test cn == CartesianIndex(0, 0, offset)

    d = [1, 3]
    offset = [2, -3]
    cn = cartesianIndexOffset(siz, d, offset)
    @test isa(cn, CartesianIndex)
    @test cn == CartesianIndex(offset[1], 0, offset[2])
end

@testset "gradient" verbose=true begin
    eps_level = 1e-6
    @testset "errors" begin
        f = rand(3, 4, 2)
        dims = 1
        Δx = [1.0, 2.0] # Too short, we need 3 entries 
        ind = [1, 2]
        @test_throws Exception gradient(f, Δx, ind, dims)
    end

    @testset "1D" begin
        x = -3.0:1.0:3.0
        f = sin.(x)
        dims = 1
        Δx = x[2]-x[1]

        # First should be a forward difference
        ind = 1
        g = gradient(f, Δx, ind, dims)[1]
        @test isapprox(g, (f[2]-f[1])/Δx, atol=eps_level)

        # Last should be a back difference
        ind = length(f)
        g = gradient(f, Δx, ind, dims)[1]
        @test isapprox(g, (f[end]-f[end-1])/Δx, atol=eps_level)

        # Not at boundary should be central difference
        ind = 2
        g = gradient(f, Δx, ind, dims)[1]
        @test isapprox(g, 0.5*(f[ind+1]-f[ind-1])/Δx, atol=eps_level)
    end

    @testset "2D" begin
        nx = 8
        ny = 14
        x = range(0.0, 2*pi, nx)
        y = range(0.0, 2*pi, ny)
        f = Matrix{Float64}(undef, length(x), length(y))
        for (i, x) in enumerate(x)
            for (j, y) in enumerate(y)
                f[i, j] = sin(x)+cos(y)
            end
        end
        dims = [1, 2]
        Δx = [x[2]-x[1], y[2]-y[1]]

        # First should be a forward difference
        ind = 1
        g = gradient(f, Δx, ind, dims)
        @test isapprox(g[1], (f[2, 1]-f[1, 1])/Δx[1], atol=eps_level)
        @test isapprox(g[2], (f[1, 2]-f[1, 1])/Δx[2], atol=eps_level)

        # Last should be a back difference
        ind = length(f)
        g = gradient(f, Δx, ind, dims)
        @test isapprox(g[1], (f[end]-f[end-1])/Δx[1], atol=eps_level)
        @test isapprox(g[2], (f[nx, ny]-f[nx, ny-1])/Δx[2], atol=eps_level)

        # Not at boundary should be central difference
        ind = nx+ceil(Int, ny/2)
        c = CartesianIndices(f)[ind]
        g = gradient(f, Δx, ind, dims)
        @test isapprox(g[1], 0.5(f[c[1]+1, c[2]]-f[c[1]-1, c[2]])/Δx[1], atol=eps_level)
        @test isapprox(g[2], 0.5(f[c[1], c[2]+1]-f[c[1], c[2]-1])/Δx[2], atol=eps_level)
    end

    @testset "Matrix entries" begin
        nx = 3
        ny = 4

        f = fill(rand(2, 3), nx, ny)
        for i in eachindex(f)
            f[i] = rand(2, 3)
        end
        x = range(0.0, 2*pi, nx)
        y = range(0.0, 2*pi, ny)

        dims = [1, 2]
        Δx = [x[2]-x[1], y[2]-y[1]]

        # First should be a forward difference
        ind = 1
        g = gradient(f, Δx, ind, dims)
        @test isapprox(g[1], (f[2, 1]-f[1, 1])/Δx[1], atol=eps_level)
        @test isapprox(g[2], (f[1, 2]-f[1, 1])/Δx[2], atol=eps_level)

        # Last should be a back difference
        ind = length(f)
        g = gradient(f, Δx, ind, dims)
        @test isapprox(g[1], (f[end]-f[end-1])/Δx[1], atol=eps_level)
        @test isapprox(g[2], (f[nx, ny]-f[nx, ny-1])/Δx[2], atol=eps_level)

        # Not at boundary should be central difference
        ind = nx+ceil(Int, ny/2)
        c = CartesianIndices(f)[ind]
        g = gradient(f, Δx, ind, dims)
        @test isapprox(g[1], 0.5(f[c[1]+1, c[2]]-f[c[1]-1, c[2]])/Δx[1], atol=eps_level)
        @test isapprox(g[2], 0.5(f[c[1], c[2]+1]-f[c[1], c[2]-1])/Δx[2], atol=eps_level)
    end
end

@testset "mixture_VonMisesFisher" verbose=true begin
    μ = [[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [-1.0, 0.0, 0.0]]
    κ = [25.0, 50.0, 100.0]
    spl = mixture_VonMisesFisher(μ, κ)

    @test isa(spl, MixtureModel)
    for i in eachindex(μ)
        @test spl.components[i].μ == μ[i]
        @test spl.components[i].κ == κ[i]
    end
end

@testset "hex8_hex20" verbose = true begin
    # Test single element 
    E = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8)]
    V = [Point{3,Float64}(-1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, -1.0, 1.0),
        Point{3,Float64}(-1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, -1.0, 1.0),
    ]
    E_hex20, V_hex20 = hex8_hex20(E, V)

    @test typeof(E_hex20) <: Vector{Hex20{Int}}
    @test E_hex20 == Hex20{Int64}[[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]]
    @test V_hex20 == Point{3,Float64}[[-1.0, -1.0, 0.0], [-1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, -1.0, 0.0],
        [-1.0, -1.0, 1.0], [-1.0, 1.0, 1.0], [1.0, 1.0, 1.0], [1.0, -1.0, 1.0],
        [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0],
        [-1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [0.0, -1.0, 1.0],
        [-1.0, -1.0, 0.5], [-1.0, 1.0, 0.5], [1.0, 1.0, 0.5], [1.0, -1.0, 0.5]]

    # Test multiple elements 
    E = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8), Hex8{Int}(5, 6, 7, 8, 9, 10, 11, 12)]
    V = [Point{3,Float64}(-1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, -1.0, 1.0),
        Point{3,Float64}(-1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, -1.0, 1.0),
        Point{3,Float64}(-1.0, -1.0, 2.0),
        Point{3,Float64}(-1.0, 1.0, 2.0),
        Point{3,Float64}(1.0, 1.0, 2.0),
        Point{3,Float64}(1.0, -1.0, 2.0),
    ]
    E_hex20, V_hex20 = hex8_hex20(E, V)

    ind = round.(Int, range(1, length(V_hex20), 6))
    @test E_hex20 == Hex20{Int64}[[1, 2, 3, 4, 5, 6, 7, 8, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24], [5, 6, 7, 8, 9, 10, 11, 12, 17, 18, 19, 20, 25, 26, 27, 28, 29, 30, 31, 32]]
    @test V_hex20[ind] == Point{3,Float64}[[-1.0, -1.0, 0.0], [1.0, 1.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 1.0], [0.0, 1.0, 2.0], [1.0, -1.0, 1.5]]
end

@testset "hex8_hex27" verbose = true begin
    # Test single element 
    E = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8)]
    V = [Point{3,Float64}(-1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, -1.0, 1.0),
        Point{3,Float64}(-1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, -1.0, 1.0),
    ]
    E_hex27, V_hex27 = hex8_hex27(E, V)

    @test typeof(E_hex27) <: Vector{Hex27{Int}}
    @test E_hex27 == Hex27{Int64}[[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 23, 25, 24, 26, 21, 22, 27]]
    @test V_hex27 == Point{3,Float64}[[-1.0, -1.0, 0.0], [-1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, -1.0, 0.0],
        [-1.0, -1.0, 1.0], [-1.0, 1.0, 1.0], [1.0, 1.0, 1.0], [1.0, -1.0, 1.0],
        [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0],
        [-1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [0.0, -1.0, 1.0],
        [-1.0, -1.0, 0.5], [-1.0, 1.0, 0.5], [1.0, 1.0, 0.5], [1.0, -1.0, 0.5],
        [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.5], [1.0, 0.0, 0.5],
        [0.0, 1.0, 0.5], [0.0, -1.0, 0.5], [0.0, 0.0, 0.5]]

    # Test multiple elements 
    E = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8), Hex8{Int}(5, 6, 7, 8, 9, 10, 11, 12)]
    V = [Point{3,Float64}(-1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, 1.0, 0.0),
        Point{3,Float64}(1.0, -1.0, 0.0),
        Point{3,Float64}(-1.0, -1.0, 1.0),
        Point{3,Float64}(-1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, 1.0, 1.0),
        Point{3,Float64}(1.0, -1.0, 1.0),
        Point{3,Float64}(-1.0, -1.0, 2.0),
        Point{3,Float64}(-1.0, 1.0, 2.0),
        Point{3,Float64}(1.0, 1.0, 2.0),
        Point{3,Float64}(1.0, -1.0, 2.0),
    ]
    E_hex27, V_hex27 = hex8_hex27(E, V)

    ind = round.(Int, range(1, length(V_hex27), 6))
    @test E_hex27 == Hex27{Int64}[[1, 2, 3, 4, 5, 6, 7, 8, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 35, 37, 36, 38, 33, 34, 44],
        [5, 6, 7, 8, 9, 10, 11, 12, 17, 18, 19, 20, 25, 26, 27, 28, 29, 30, 31, 32, 40, 42, 41, 43, 34, 39, 45]]
    @test V_hex27[ind] == Point{3,Float64}[[-1.0, -1.0, 0.0], [-1.0, 1.0, 2.0], [1.0, 0.0, 1.0], [1.0, 0.0, 2.0], [1.0, 0.0, 0.5], [0.0, 0.0, 1.5]]
end

@testset "svdRotPerms" verbose=true begin
    Q = RotMatrix3{Float64}([1.0 0.0 0.0;
        0.0 1.0 0.0;
        0.0 0.0 1.0])

    Q_set = svdRotPerms(Q)
    @test Q_set == RotMatrix3{Float64}[[1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0],
        [1.0 -0.0 -0.0; 0.0 -1.0 -0.0; 0.0 -0.0 -1.0],
        [-1.0 0.0 -0.0; -0.0 1.0 -0.0; -0.0 0.0 -1.0],
        [-1.0 -0.0 0.0; -0.0 -1.0 0.0; -0.0 -0.0 1.0]]

end

@testset "surface_svd" verbose=true begin
    # No centre provided but centered
    F, V = geosphere(3, 1.0)
    V = [Point{3,Float64}(v[1]*2.0, v[2]*3.0, v[3]*0.5) for v in V]
    S = surface_svd(F, V; centre=nothing)
    R = S.V
    n = [0.0, 1.0, 0.0]
    @test (isapprox(R[:, 1], n, atol=1e-6) || isapprox(R[:, 1], -n, atol=1e-6))
    n = [1.0, 0.0, 0.0]
    @test (isapprox(R[:, 2], n, atol=1e-6) || isapprox(R[:, 2], -n, atol=1e-6))
    n = [0.0, 0.0, 1.0]
    @test (isapprox(R[:, 3], n, atol=1e-6) || isapprox(R[:, 3], -n, atol=1e-6))

    # No centre provided and not centered
    F, V = geosphere(3, 1.0)
    pc = Point{3,Float64}(5.0, 2.0, -10.0)
    V = [Point{3,Float64}(v[1]*2.0, v[2]*3.0, v[3]*0.5) for v in V]
    V .+= pc
    S = surface_svd(F, V; centre=nothing)
    R = S.V
    n = [0.0, 1.0, 0.0]
    @test (isapprox(R[:, 1], n, atol=1e-6) || isapprox(R[:, 1], -n, atol=1e-6))
    n = [1.0, 0.0, 0.0]
    @test (isapprox(R[:, 2], n, atol=1e-6) || isapprox(R[:, 2], -n, atol=1e-6))
    n = [0.0, 0.0, 1.0]
    @test (isapprox(R[:, 3], n, atol=1e-6) || isapprox(R[:, 3], -n, atol=1e-6))

    #Centre provided
    F, V = geosphere(3, 1.0)
    pc = Point{3,Float64}(5.0, 2.0, -10.0)
    V = [Point{3,Float64}(v[1]*2.0, v[2]*3.0, v[3]*0.5) for v in V]
    V .+= pc
    S = surface_svd(F, V; centre=pc)
    R = S.V
    n = [0.0, 1.0, 0.0]
    @test (isapprox(R[:, 1], n, atol=1e-6) || isapprox(R[:, 1], -n, atol=1e-6))
    n = [1.0, 0.0, 0.0]
    @test (isapprox(R[:, 2], n, atol=1e-6) || isapprox(R[:, 2], -n, atol=1e-6))
    n = [0.0, 0.0, 1.0]
    @test (isapprox(R[:, 3], n, atol=1e-6) || isapprox(R[:, 3], -n, atol=1e-6))
end

@testset "surface_align_svd" verbose=true begin
    # Get coordinates of set 1
    fileName_mesh = joinpath(comododir(), "assets", "stl", "stanford_bunny_low.stl")
    M = load(fileName_mesh)
    F1 = tofaces(faces(M))
    V1 = topoints(coordinates(M))
    F1, V1, _, _ = mergevertices(F1, V1)

    s = norm(maxp(V1)-minp(V1)) # rough object size metric
    pm1 = surface_centroid(F1, V1)
    pc1 = Point{3,Float64}(0.2*s, -0.1*s, 0.25*s)
    V1 = [v-pm1 + pc1 for v ∈ V1]

    # Get coordinates of set 2 
    F2 = deepcopy(F1)
    V2 = deepcopy(V1)

    pm2 = surface_centroid(F2, V2)

    Q = RotXYZ(0.0, -0.6*π, 0.8*π) # Define a rotation tensor using Euler angles

    pm2 = surface_centroid(F2, V2)
    pc2 = Point{3,Float64}(-0.2*s, 0.1*s, -0.25*s)
    V2 = [Point{3,Float64}(Q*(v-pm2)) + pc2 for v ∈ V2]

    V2p = surface_align_svd(F1, V1, F2, V2)

    @test isapprox(V1, V2p, atol=1e-3)
end

@testset "icp" verbose=true begin
    # Get coordinates of set 1
    fileName_mesh = joinpath(comododir(), "assets", "stl", "stanford_bunny_low.stl")
    M = load(fileName_mesh)
    F1 = tofaces(faces(M))
    V1 = topoints(coordinates(M))
    F1, V1, _, _ = mergevertices(F1, V1)

    s = norm(maxp(V1)-minp(V1)) # rough object size metric
    pm1 = surface_centroid(F1, V1)
    pc1 = Point{3,Float64}(0.2*s, -0.1*s, 0.25*s)
    V1 = [v-pm1 + pc1 for v ∈ V1]

    # Get coordinates of set 2 
    F2 = deepcopy(F1)
    V2 = deepcopy(V1)

    pm2 = surface_centroid(F2, V2)
    X = [v[1]-pm2[1] for v in V2]
    B = [mean(X[collect(f)])>0.0 for f in F2]
    numPointsOriginal = length(V2)
    F2, V2 = subtri_dual_local(F2, V2, B; smooth=false)

    Q = RotXYZ(0.0, -0.6*π, 0.8*π) # Define a rotation tensor using Euler angles

    pm2 = surface_centroid(F2, V2)
    pc2 = Point{3,Float64}(-0.2*s, 0.1*s, -0.25*s)
    V2 = [Point{3,Float64}(Q*(v-pm2)) + pc2 for v ∈ V2]

    # Pre-align using SVD directions (principal component directions)
    V2_p1 = surface_align_svd(F1, V1, F2, V2)

    # Use ICP to align surface 2 with surface 1
    s = 0 # Use smallest (0=default), first (1), or second (2) surface to compote distances to 
    n = 100 # Maximum number of iterations
    tol = 1e-6 # Tollerance on summed distance difference wrt previous iteration

    # s=0 and first is smallest leading to s=1
    V2_p2 = icp(V1, V2_p1; n=100, s=0, tol=tol)
    @test all(norm.(V1 .- V2_p2[1:numPointsOriginal]) .< 3.0)

    # s=0 and second is smallest leading to s=2
    V1_p2 = icp(V2_p1, V1; n=100, s=0, tol=tol)
    @test all(norm.(V1_p2 .- V2_p1[1:numPointsOriginal]) .< 3.0)

    # Specifically request s=1
    V2_p2 = icp(V1, V2_p1; n=100, s=1, tol=tol)
    @test all(norm.(V1 .- V2_p2[1:numPointsOriginal]) .< 3.0)

    # Specifically request s=2
    V2_p2 = icp(V1, V2_p1; n=100, s=2, tol=tol)
    @test all(norm.(V1 .- V2_p2[1:numPointsOriginal]) .< 3.0)

    # Test errors
    s = 3
    @test_throws ArgumentError icp(V1, V2_p1; n=100, s=s, tol=tol)
end

@testset "cylinder" verbose=true begin
    eps_level = 1e-4

    r = 5.0 # Cylinder radius
    h = 5.0 # Cylinder height
    nr = 10 # Number of points in radial dir
    nh = 8 # Number of points in height dir

    F, V = cylinder(r, h, nr, nh; direction=:positive, face_type=:quad, face_orientation=:outward)
    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V]
    @test length(V) == nr*nh
    @test length(F) == nr*(nh-1)
    @test isa(F, Vector{QuadFace{Int}})
    @test isapprox(maximum(z), h, atol=eps_level)
    @test isapprox(minimum(z), 0.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)

    F, V = cylinder(r, h, nr, nh; direction=:both, face_type=:forwardslash, face_orientation=:outward)
    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V]
    @test length(V) == nr*nh
    @test length(F) == 2*nr*(nh-1)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isapprox(maximum(z), h/2.0, atol=eps_level)
    @test isapprox(minimum(z), -h/2.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)

    # Test in outward normals grows shape
    N = vertexnormal(F, V)
    VN = V .+ N
    rVN = [norm(v[1:2]) for v in VN]
    @test isapprox(mean(rVN), r+1.0, atol=0.1)

    F, V = cylinder(r, h, nr, nh; direction=:both, face_type=:forwardslash, face_orientation=:inward)
    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V]
    @test length(V) == nr*nh
    @test length(F) == 2*nr*(nh-1)
    @test isa(F, Vector{TriangleFace{Int}})
    @test isapprox(maximum(z), h/2.0, atol=eps_level)
    @test isapprox(minimum(z), -h/2.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)

    # Test in inward normals shrink shape
    N = vertexnormal(F, V)
    VN = V .+ N
    rVN = [norm(v[1:2]) for v in VN]
    @test isapprox(mean(rVN), r-1.0, atol=0.1)

    face_type_set = (:forwardslash, :backslash, :tri_even)
    for face_type in face_type_set        
        F, V = cylinder(r, h, nr, nh; direction=:positive, face_type=face_type, face_orientation=:outward)
        z = [v[3] for v in V]
        rV = [norm(v[1:2]) for v in V]
        @test length(V) == nr*nh
        @test length(F) == 2*nr*(nh-1)
        @test isa(F, Vector{TriangleFace{Int}})
        @test isapprox(maximum(z), h, atol=eps_level)
        @test isapprox(minimum(z), 0.0, atol=eps_level)
        @test isapprox(mean(rV), r, atol=0.1)
    end

    # Test nh=0
    face_type_set = (:forwardslash, :backslash, :tri_even)
    for face_type in face_type_set
        F, V = cylinder(r, h, nr, 0; direction=:positive, face_type=face_type, face_orientation=:outward)
        nh = round(Int, length(V)/nr)
        z = [v[3] for v in V]
        rV = [norm(v[1:2]) for v in V]
        @test length(V) == nr*nh
        @test length(F) == 2*nr*(nh-1)
        @test isa(F, Vector{TriangleFace{Int}})
        @test isapprox(maximum(z), h, atol=eps_level)
        @test isapprox(minimum(z), 0.0, atol=eps_level)
        @test isapprox(mean(rV), r, atol=0.1)
    end

    @test_throws ArgumentError F, V = cylinder(r, h, nr, nh; direction=:positive, face_type=:quad, face_orientation=:wrong)
end

@testset "tricylinder" verbose=true begin
    eps_level = 1e-2

    r = 2.0 # Cylinder radius
    h = 8.0 # Cylinder height

    # Using splitting for regular cap meshes
    n_set = (1, 1, 2, 2)
    pointSpacing_set = (1.0, 0.5, 0.3, 0.3)
    face_type_set = (:tri, :tri, :backslash, :forwardslash)
    nh = 5 # uneven 

    # Loop over options
    for i in eachindex(n_set)
        # Split iteration based
        F, V, C = tricylinder(r, h, n_set[i]; nh=nh, face_type=face_type_set[i])
        F_side = F[C .== 3]
        indSide = elements2indices(F_side)
        nr = 6*(2^n_set[i])
        @test length(F_side) == 2*nr*(nh-1)

        z = [v[3] for v in V]
        rV = [norm(v[1:2]) for v in V[indSide]]
        @test isa(F, Vector{TriangleFace{Int}})
        @test isapprox(maximum(z), h/2.0, atol=eps_level)
        @test isapprox(minimum(z), -h/2.0, atol=eps_level)
        @test isapprox(mean(rV), r, atol=eps_level)

        # Point spacing based
        F, V, C = tricylinder(r, h, pointSpacing_set[i]; nh=nh, face_type=face_type_set[i])
        F_side = F[C .== 3]
        indSide = elements2indices(F_side)
        nr = round(Int, length(indSide)/nh)
        @test length(F_side) == 2*nr*(nh-1)

        z = [v[3] for v in V]
        rV = [norm(v[1:2]) for v in V[indSide]]
        @test isa(F, Vector{TriangleFace{Int}})
        @test isapprox(maximum(z), h/2.0, atol=eps_level)
        @test isapprox(minimum(z), -h/2.0, atol=eps_level)
        @test isapprox(mean(rV), r, atol=eps_level)

        # Point spacing based, nh=0
        F, V, C = tricylinder(r, h, pointSpacing_set[i]; nh=0, face_type=face_type_set[i])
        F_side = F[C .== 3]
        indSide = elements2indices(F_side)
        nr = round(Int, length(indSide)/nh)
        # @test length(F_side) == 2*nr*(nh-1)

        z = [v[3] for v in V]
        rV = [norm(v[1:2]) for v in V[indSide]]
        @test isa(F, Vector{TriangleFace{Int}})
        @test isapprox(maximum(z), h/2.0, atol=eps_level)
        @test isapprox(minimum(z), -h/2.0, atol=eps_level)
        @test isapprox(mean(rV), r, atol=eps_level)

        @test_throws Exception tricylinder(r, h, n_set[i]; nh=0, face_type=:wrong)
        @test_throws Exception tricylinder(r, h, pointSpacing_set[i]; nh=0, face_type=:wrong)
    end

    # Even nh and :tri
    n = 2
    F, V, C = tricylinder(r, h, n; nh=4, face_type=:tri)
    F_side = F[C .== 3]
    indSide = elements2indices(F_side)
    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V[indSide]]
    @test isa(F, Vector{TriangleFace{Int}})
    @test isapprox(maximum(z), h/2.0, atol=eps_level)
    @test isapprox(minimum(z), -h/2.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)

    # nh=0
    n = 2
    F, V, C = tricylinder(r, h, n; nh=0, face_type=:forwardslash)
    F_side = F[C .== 3]
    indSide = elements2indices(F_side)
    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V[indSide]]
    @test isa(F, Vector{TriangleFace{Int}})
    @test isapprox(maximum(z), h/2.0, atol=eps_level)
    @test isapprox(minimum(z), -h/2.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)

    pointSpacing = r/10.0
    F, V, C = tricylinder(r, h, n; nh=0, face_type=:tri)
    F_side = F[C .== 3]
    indSide = elements2indices(F_side)
    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V[indSide]]
    @test isa(F, Vector{TriangleFace{Int}})
    @test isapprox(maximum(z), h/2.0, atol=eps_level)
    @test isapprox(minimum(z), -h/2.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)

end

@testset "quadcylinder" verbose=true begin
    eps_level = 1e-4
    r = 5.0
    h = 10.0
    n = 2
    nh = 5
    F, V, C = quadcylinder(r, h, n; nh=nh)
    F_side = F[C .== 3]
    indSide = elements2indices(F_side)

    nr = 8*(2^n)
    @test length(F_side) == nr*(nh-1)
    @test length(indSide) == nr*nh

    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V[indSide]]

    @test isa(F, Vector{QuadFace{Int}})
    @test isapprox(maximum(z), h/2.0, atol=eps_level)
    @test isapprox(minimum(z), -h/2.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)

    #Testing nh = 0 
    F, V, C = quadcylinder(r, h, n; nh=0)

    F_side = F[C .== 3]
    indSide = elements2indices(F_side)
    z = [v[3] for v in V]
    rV = [norm(v[1:2]) for v in V[indSide]]

    @test isa(F, Vector{QuadFace{Int}})
    @test isapprox(maximum(z), h/2.0, atol=eps_level)
    @test isapprox(minimum(z), -h/2.0, atol=eps_level)
    @test isapprox(mean(rV), r, atol=eps_level)
end

@testset "wsdf" verbose=true begin
    eps_level = 1e-2

    # Upward line point set
    n = 20
    h = 15.0
    V = collect(range(Point{3,Float64}(0.0, 0.0, -h/2.0), Point{3,Float64}(0.0, 0.0, h/2.0), n))
    r = 10.0
    R = fill(10.0, n)

    # Define grid ranges
    voxelSize = (1.0, 1.0, 1.0)
    xr = (-1.2*r):voxelSize[1]:(1.2*r)
    yr = (-1.3*r):voxelSize[2]:(1.3*r)
    zr = (-h/2.0):voxelSize[3]:(h/2.0)

    @testset "weighted" begin
        # Now compute radius weighted signed distance field
        M = wsdf(xr, yr, zr, V, R; closest_type=:weighted)
        siz = size(M)

        # Check type
        @test isa(M, Array{Float64,3})

        # Check size
        @test siz[1] == length(xr)
        @test siz[2] == length(yr)
        @test siz[3] == length(zr)

        # Check geometry retrievable from image 
        FM, VM = getisosurface(M; x=xr, y=yr, z=zr, level=0.0, cap=false, padValue=1e8) # level set surface

        rM = mean([sqrt(p[1]^2+p[2]^2) for p in VM]) # Mean radius
        @test isapprox(rM, r, atol=eps_level) # Check radius

        z = [p[3] for p in VM]
        hM = maximum(z)-minimum(z)
        @test isapprox(hM, h, atol=eps_level)
    end

    @testset "nearest" begin
        # Now compute radius weighted signed distance field
        M = wsdf(xr, yr, zr, V, R; closest_type=:nearest)
        siz = size(M)

        # Check type
        @test isa(M, Array{Float64,3})

        # Check size
        @test siz[1] == length(xr)
        @test siz[2] == length(yr)
        @test siz[3] == length(zr)

        # Check geometry retrievable from image 
        FM, VM = getisosurface(M; x=xr, y=yr, z=zr, level=0.0, cap=false, padValue=1e8) # level set surface

        rM = mean([sqrt(p[1]^2+p[2]^2) for p in VM]) # Mean radius
        @test isapprox(rM, r, atol=eps_level) # Check radius

        z = [p[3] for p in VM]
        hM = maximum(z)-minimum(z)
        @test isapprox(hM, h, atol=eps_level)
    end

    @testset "Errors" begin
        @test_throws ArgumentError wsdf(xr, yr, zr, V, R; closest_type=:wrong)
    end
end

@testset "quadsphere" verbose=true begin
    eps_level = 1e-4

    # Test cube case with no refinement
    r = 1.5
    pointSpacing = r*10.0
    F, V, C = quadsphere(r, pointSpacing)

    @test length(V) == 8
    @test length(F) == 6
    @test isapprox(norm.(V), fill(r, length(V)), atol=eps_level)
    @test length(unique(C)) == 6

    # Test refined version with point spacing
    r = 2.0
    pointSpacing = r/10.0
    F, V, C = quadsphere(r, pointSpacing)

    @test isapprox(norm.(V), fill(r, length(V)), atol=eps_level)
    @test length(unique(C)) == 6
end

@testset "subedge" verbose=true begin
    @testset "Single edge" begin
        V = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(1.0, 0.0, 0.0)]

        E = [LineFace{Int}(1, 2)]

        # Test no splitting
        Es, Vs = subedge(E, V, 0)
        @test Es == E
        @test Vs == V

        # Test single split step
        Es, Vs = subedge(E, V, 1)
        @test Vs[end] == mean(V) # New point is mid edge

        for method in (:linear, :smooth)
            indInitial = 1:length(V)
            for n = 0:2
                Es, Vs = subedge(E, V, n; method=method)

                # No type changes
                @test typeof(V) == typeof(Vs)
                @test typeof(E) == typeof(Es)

                # Correct number of points and edges
                @test length(Vs) == length(V) + (2^n-1)*length(E)
                @test length(Es) == (2^n)*length(E)

                # Initial unchanged for both methods for straight line
                @test V == Vs[indInitial]
            end
        end
    end

    @testset "Branched edges" begin
        V = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(0.5, 0.0, 0.0),
            Point{3,Float64}(1.0, 0.0, -0.5),
            Point{3,Float64}(0.0, 0.5, 0.0),
            Point{3,Float64}(0.0, 1.0, 0.5),
            Point{3,Float64}(-0.5, 0.0, 0.0),
            Point{3,Float64}(-1.0, 0.0, 0.5),
            Point{3,Float64}(0.0, -0.5, 0.0),
            Point{3,Float64}(0.0, -1.0, -0.5),
        ]

        E = [LineFace{Int}(1, 2),
            LineFace{Int}(2, 3),
            LineFace{Int}(1, 4),
            LineFace{Int}(4, 5),
            LineFace{Int}(1, 6),
            LineFace{Int}(6, 7),
            LineFace{Int}(1, 8),
            LineFace{Int}(8, 9),
        ]

        for method in (:linear, :smooth)
            indInitial = 1:length(V)
            con_V2V = con_vertex_vertex(E, V)
            indBranch = findall(length.(con_V2V) .> 2)
            for n = 0:2
                Es, Vs = subedge(E, V, n; method=method)

                # No type changes
                @test typeof(V) == typeof(Vs)
                @test typeof(E) == typeof(Es)

                # Correct number of points and edges
                @test length(Vs) == length(V) + (2^n-1)*length(E)
                @test length(Es) == (2^n)*length(E)

                if method==:linear
                    # Initial unchanged for linear
                    @test V == Vs[indInitial]
                elseif method==:smooth
                    # Branch points remain unchanged
                    @test V[indBranch] == Vs[indBranch]
                end
            end
        end
    end

    @testset "Errors" begin
        V = [Point{3,Float64}(0.0, 0.0, 0.0),
            Point{3,Float64}(1.0, 0.0, 0.0)]
        E = [LineFace{Int}(1, 2)]
        @test_throws ArgumentError subedge(E, V, 1; method=:wrong)
    end
end

@testset "cutends" verbose=true begin
    voxelSize = (2.0, 2.0, 2.0)

    pointSpacing = 2.0
    rb = 60.0
    nc = 150
    V1 = [Point{3,Float64}(rb*cos(t), rb*sin(t), 0.0) for t in range(0.0, 1.3*pi, nc)]
    R1 = collect(range(40.0, 20.0, nc))

    # Define grid for distance computation, here based on input curve
    rMax = maximum(R1)
    p_min = minp(V1)
    p_max = maxp(V1)
    numVoxelsAdd = 2
    p_offset = Point{3,Float64}(rMax+numVoxelsAdd*voxelSize[1], rMax+numVoxelsAdd*voxelSize[2], rMax+numVoxelsAdd*voxelSize[3])
    p_origin = p_min - p_offset
    p_end = p_max + p_offset

    # Define grid ranges
    xr = p_origin[1]:voxelSize[1]:p_end[1]
    yr = p_origin[2]:voxelSize[2]:p_end[2]
    zr = p_origin[3]:voxelSize[3]:p_end[3]

    # Now computed radius weighted signed distance field
    M = wsdf(xr, yr, zr, V1, R1; closest_type=:weighted)
    siz = size(M)

    # Compute level set surface for visualisation
    FM, VM = getisosurface(M; x=xr, y=yr, z=zr, level=0.0, cap=false, padValue=1e8)
    # VM = smoothmesh_hc(FM, VM, 25)

    ## Cut branches

    # Define cutting vectors and origins e.g. graph end points and end directions
    nz = Point{3,Float64}(0.0, 0.0, 1.0)
    P_cut_vec = normalizevector.([cross(V1[1], nz), cross(nz, V1[end])]) # Vectors pointing to distance origin
    # P_cut_vec = [normalizevector(V1[1]-V1[2]), normalizevector(V1[end]-V1[end-1])] # Vectors pointing to distance origin
    P_cut_origins = [V1[1], V1[end]] # Origins for vectors
    D_cut_vec = [π .* R1[1], π .* R1[end]] # Distance from origin to consider for cut

    FMc, VMc = cutends(FM, VM, P_cut_origins, P_cut_vec, D_cut_vec)

    Eb = boundaryedges(FMc)
    G = meshgroup(Eb)
    numGroups = maximum(G)

    ind1 = elements2indices(Eb[G .== 1])
    ind2 = elements2indices(Eb[G .== 2])
    p1 = mean(VMc[ind1])
    p2 = mean(VMc[ind2])
    @test numGroups == 2 # Should have two boundary curves after cut

    # Rough check if centers of boundaries are close to P_cut_origins
    @test isapprox(p1, P_cut_origins[1], atol=pointSpacing) || isapprox(p1, P_cut_origins[2], atol=pointSpacing)
    @test isapprox(p2, P_cut_origins[1], atol=pointSpacing) || isapprox(p2, P_cut_origins[2], atol=pointSpacing)
end

@testset "meshgeodesic" verbose=true begin
    @testset "Triangulated sphere north-south" begin
        sigdigits = 3
        # Create sphere and get path from north to south which should approximate π*r
        r = 10.0 # Sphere radius
        F, V = geosphere(5, r) # Sphere faces and vertices 
        z = [v[3] for v ∈ V] # Z coordinates to help find north and south 
        indStart = findmax(z)[2] # North pole  
        indEnd = findmin(z)[2] # South pole
        pathVec, distVec = meshgeodesic(F, V, indStart, indEnd) # Get geodesic path

        @test pathVec[1] == indStart
        @test pathVec[end] == indEnd
        @test round(distVec[end], sigdigits=sigdigits) == round(π*r, sigdigits=sigdigits)
    end

    @testset "Quadrangulated sphere north-south" begin
        sigdigits = 3
        r = 1.0
        n = 5 # Number of refinement steps from cube
        F, V, C = subquadsphere(n, r)
        z = [v[3] for v ∈ V] # Z coordinates to help find north and south 
        indStart = findmax(z)[2] # North pole  
        indEnd = findmin(z)[2] # South pole
        pathVec, distVec = meshgeodesic(F, V, indStart, indEnd) # Get geodesic path

        @test pathVec[1] == indStart
        @test pathVec[end] == indEnd
        @test round(distVec[end], sigdigits=sigdigits) == round(π*r, sigdigits=sigdigits)
    end

    @testset "Quad cube lead diagonal corners" begin
        sigdigits = 6
        w = 3.0
        boxDim = [w, w, w] # Dimensions for the box in each direction
        boxEl = [5, 5, 5] # Number of elements to use in each direction 
        F, V, C = quadbox(boxDim, boxEl)
        _, indStart = findmin(norm.(V .- Point{3,Float64}(boxEl[1]/2.0, boxEl[2]/2.0, boxEl[3]/2.0)))
        _, indEnd = findmin(norm.(V .- Point{3,Float64}(-boxEl[1]/2.0, -boxEl[2]/2.0, -boxEl[3]/2.0)))
        pathVec, distVec = meshgeodesic(F, V, indStart, indEnd) # Get geodesic path

        @test pathVec[1] == indStart
        @test pathVec[end] == indEnd
        @test round(distVec[end], sigdigits=sigdigits) == round(w+sqrt(2)*w, sigdigits=sigdigits)
    end
end


@testset "spiralpoints_sphere" verbose = true begin
    N = 125 # Number of points
    r = 2.25 # Radius of sphere
    V = spiralpoints_sphere(N, r)

    # Testing 
    R = norm.(V)
    @test length(V) == N
    @test all(isapprox.(R, r, atol=1e-9))
end

@testset "spiralpoints_disc" verbose = true begin
    N = 125 # Number of points
    r = 2.25 # Radius of disc
    V = spiralpoints_disc(N, r)

    # Testing 
    R = norm.(V)
    @test length(V) == N
    @test all(R .<= r)
end

@testset "hextube" verbose = true begin
    @testset "5x2x2 hex tube" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        nθ = 5
        nr = 2
        nz = 2
        E, V, F, Fb, CFb_type = hextube(Ri, Ro, L, nθ, nr, nz)
        @test E[10] == [10, 6, 11, 15, 25, 21, 26, 30]
    end
    @testset "5x5x5 hex tube" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        nθ = 5
        nr = 5
        nz = 5
        E, V, F, Fb, CFb_type = hextube(Ri, Ro, L, nθ, nr, nz)
        @test length(E) == nθ * nr * nz
    end
end

@testset "tettube" verbose = true begin
    @testset "1x1x1 tet tube with meshType=3" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        nθ = 1
        nr = 1
        nz = 1
        @test_throws ArgumentError tettube(Ri, Ro, L, nθ, nr, nz; meshType=3)
    end
    @testset "5x5x5 tet tube with meshType=3" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        nθ = 5
        nr = 5
        nz = 5
        E, V, F, Fb, CFb_type = tettube(Ri, Ro, L, nθ, nr, nz; meshType=3)
        @test length(E) == 6 * nθ * nr * nz
    end
    @testset "5x5x5 tet tube meshType=1" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        nθ = 5
        nr = 5
        nz = 5
        E, V, F, Fb, CFb_type = tettube(Ri, Ro, L, nθ, nr, nz; meshType=1)
        @test length(E) == 5 * nθ * nr * nz
    end
    @testset "5x5x5 tet tube meshType=2" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        nθ = 5
        nr = 5
        nz = 5
        E, V, F, Fb, CFb_type = tettube(Ri, Ro, L, nθ, nr, nz; meshType=2)
        @test length(E) == 5 * nθ * nr * nz
    end
end

@testset "tetgen_tube" verbose = true begin
    @testset "pointSpacing 2.0" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        pointSpacing = 2.0
        E, V, F, CE, Fbq, CFb_type = tetgen_tube(Ri, Ro, L, pointSpacing)
        Fb1 = boundaryfaces(F)
        @test length(Fb1) == length(Fbq)
        @test typeof(Fb1) == typeof(F)
    end
    @testset "pointSpacing 0.1" begin
        Ri, Ro = 20.0, 25.0
        L = 80.0
        pointSpacing = 0.8
        E, V, F, CE, Fbq, CFb_type = tetgen_tube(Ri, Ro, L, pointSpacing)
        Fb1 = boundaryfaces(F)
        @test length(Fb1) == length(Fbq)
        @test typeof(Fb1) == typeof(F)
    end
end

@testset "ngon6_tri6" verbose = true begin
    f = NgonFace{6,Int}(1, 4, 2, 5, 3, 6)
    f_Tri6 = ngon6_tri6(f)
    @test f_Tri6 == Tri6{Int}(collect(1:6))

    F = [NgonFace{6,Int}(1, 4, 2, 5, 3, 6),
        NgonFace{6,Int}(7, 10, 8, 11, 9, 12)]
    F_Tri6 = ngon6_tri6(F)
    @test F_Tri6[1] == Tri6{Int}(collect(1:6))
    @test F_Tri6[2] == Tri6{Int}(collect(7:12))
end

@testset "tri6_ngon6" verbose = true begin
    f = Tri6{Int}(collect(1:6))
    f_Ngon6 = tri6_ngon6(f)
    @test f_Ngon6 == NgonFace{6,Int}(1, 4, 2, 5, 3, 6)

    F = [Tri6{Int}(collect(1:6)),
        Tri6{Int}(collect(7:12))]
    F_Ngon6 = tri6_ngon6(F)
    @test F_Ngon6[1] == NgonFace{6,Int}(1, 4, 2, 5, 3, 6)
    @test F_Ngon6[2] == NgonFace{6,Int}(7, 10, 8, 11, 9, 12)
end

@testset "ngon8_quad8" verbose = true begin
    f = NgonFace{8,Int}(1, 5, 2, 6, 3, 7, 4, 8)
    f_Quad8 = ngon8_quad8(f)
    @test f_Quad8 == Quad8{Int}(collect(1:8))

    F = [NgonFace{8,Int}(1, 5, 2, 6, 3, 7, 4, 8),
        NgonFace{8,Int}(9, 13, 10, 14, 11, 15, 12, 16)]
    F_Quad8 = ngon8_quad8(F)
    @test F_Quad8[1] == Quad8{Int}(collect(1:8))
    @test F_Quad8[2] == Quad8{Int}(collect(9:16))
end

@testset "quad8_ngon8" verbose = true begin
    f = Quad8{Int}(collect(1:8))
    f_Ngon8 = quad8_ngon8(f)
    @test f_Ngon8 == NgonFace{8,Int}(1, 5, 2, 6, 3, 7, 4, 8)

    F = [Quad8{Int}(collect(1:8)),
        Quad8{Int}(collect(9:16))]
    F_Ngon6 = quad8_ngon8(F)
    @test F_Ngon6[1] == NgonFace{8,Int}(1, 5, 2, 6, 3, 7, 4, 8)
    @test F_Ngon6[2] == NgonFace{8,Int}(9, 13, 10, 14, 11, 15, 12, 16)
end

@testset "fitplane" verbose = true begin
    eps_level = 1e-6 # Precission level for testing

    # True coefficients
    A_true = 0.25
    B_true = -0.3
    C_true = -5.0

    # Create nominal plane data 
    plateDim = [4.0, 8.0]
    plateElem = [12, 12]
    F, V, _, _ = quadplate(plateDim, plateElem; orientation=:up)
    for testCase = 1:3
        if testCase==1 # x=Ay+Bz+C            
            # Rotate the coordinates
            Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
            Vt = [Point{3,Float64}(Q*v) for v ∈ V] # Rotate the coordinates 
            Vt = [Point{3,Float64}((A_true*p[2]+B_true*p[3]+C_true), p[2], p[3]) for p in Vt]
            A, B, C = fitplane(Vt; direction=1) # Now fit plane of form x=Ay+Bz+C
        elseif testCase==2 # y=Ax+Bz+C
            # Rotate the coordinates
            Q = RotXYZ(0.5*π, 0.0, 0.0) # Define a rotation tensor using Euler angles
            Vt = [Point{3,Float64}(Q*v) for v ∈ V] # Rotate the coordinates
            Vt = [Point{3,Float64}(p[1], (A_true*p[1]+B_true*p[3]+C_true), p[3]) for p in Vt]
            A, B, C = fitplane(Vt; direction=2) # Now fit plane of form y=Ax+Bz+C
        elseif testCase==3 # z=Ax+By+C
            Vt = [Point{3,Float64}(p[1], p[2], (A_true*p[1]+B_true*p[2]+C_true)) for p in V]
            A, B, C = fitplane(Vt; direction=3) # Now fit plane of form z=Ax+By+C
        end
        @test isapprox(A, A_true, atol=eps_level)
        @test isapprox(B, B_true, atol=eps_level)
        @test isapprox(C, C_true, atol=eps_level)
    end
end

@testset "torus" verbose = true begin
    eps_level = 0.05 # Rough due to point spacing effect
    r1 = 3.0
    r2 = 5.0
    n1 = 24
    n2 = 75 # Use an uneven number for :tri and :tri_even if a homogeneous result is needed
    face_types = (:quad, :forwardslash, :backslash, :tri, :tri_even)
    pointSpacings = (0.5, 0.2, 0.5, 0.3, 0.5)
    spacing_types = (:inner, :middle, :middle, :middle, :outer)

    for (i, face_type) in enumerate(face_types)
        F, V = torus(r1, r2, n1, n2; face_type=face_type)
        R = norm.(V)
        @test isapprox(minimum(R), r2-r1, atol=eps_level)
        @test isapprox(maximum(R), r2+r1, atol=eps_level)
    end

    for (i, pointSpacing) in enumerate(pointSpacings)
        spacing_type = spacing_types[i]
        F, V = torus(r1, r2, pointSpacing; face_type=:quad, spacing_type=spacing_type)
        R = norm.(V)
        @test isapprox(minimum(R), r2-r1, atol=eps_level)
        @test isapprox(maximum(R), r2+r1, atol=eps_level)
    end
    @test_throws Exception torus(r1, r2, pointSpacings[1]; face_type=:quad, spacing_type=:wrong)
end

@testset "Comodo._interleaved_range" verbose = true begin
    x = range(0.0, 2.0, 5)
    xi = Comodo._interleaved_range(x)
    @test xi == -0.25:0.5:2.25

    x = -3.0:1.0:3.0
    xi = Comodo._interleaved_range(x)
    @test xi == -3.5:1.0:3.5
end

@testset "inmesh_voxels" verbose = true begin
    # Create a 1x1x1 cube
    w = 1.0
    F, V = cube(w/2.0*sqrt(3)) # Cube quad mesh data 
    F = quad2tri(F, V) # Convert to triangles 

    # Create 3-step range from edge to opposing edge in 3 steps
    xr = range(-w/2.0, w/2.0, 3)
    C = inmesh_voxels(F, V, xr, xr, xr; tolEps=eps(Float64))

    # Check for known result, corners get 1, mid-edge get 2, mid-face get 4, mid element gets 8. 
    @test C == [1 2 1; 2 4 2; 1 2 1;;; 2 4 2; 4 8 4; 2 4 2;;; 1 2 1; 2 4 2; 1 2 1]
end

@testset "unused_indices" verbose = true begin
    # Empty input (should return all indices)
    E = Vector{TriangleFace{Int}}()
    V = Vector{Point{Float64}}(undef, 7)
    ind = unused_indices(E, V)
    @test ind == collect(1:length(V))

    # Empty input and empty point set (should return empty)
    E = Vector{TriangleFace{Int}}()
    V = Vector{Point{Float64}}()
    ind = unused_indices(E, V)
    @test isempty(ind)

    # All point used (should return empty)
    E = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(4, 5, 6, 7)]
    V = Vector{Point{Float64}}(undef, 7)
    ind = unused_indices(E, V)
    @test isempty(ind)

    # 7 out of 11 points used point used (should return 4 indices)
    E = [QuadFace{Int}(1, 2, 3, 4), QuadFace{Int}(4, 5, 6, 7)]
    V = Vector{Point{Float64}}(undef, 11)
    ind = unused_indices(E, V)
    @test ind == collect(8:11)

    # 8 out of 15 points used point used (should return empty)
    E = [Hex8{Int}(1, 2, 3, 4, 5, 6, 7, 8)]
    V = Vector{Point{Float64}}(undef, 15)
    ind = unused_indices(E, V)
    @test ind == collect(9:15)
end

@testset "getcontours" verbose = true begin
    eps_tol = 1e-4
    x = range(-2.0, 2.0, 200)
    y = range(-2.0, 2.0, 200)
    z = Matrix{Float64}(undef, (length(x), length(y)))
    for (i, x) in enumerate(x)
        for (j, y) in enumerate(y)
            z[i, j] = sqrt(x^2 + y^2)      
        end
    end
    level = 1.5
    Pc = getcontours(z; level=level, x=x, y=y)
    R = [norm(p) for p in Pc[1]]

    @test length(Pc)==1 
    @test all(isapprox.(R, level, atol=eps_tol))

    x = range(0.0, 1.0, 200)
    y = range(0.0, 1.0, 200)
    z = Matrix{Float64}(undef, (length(x), length(y)))
    for (i, x) in enumerate(x)
        for (j, y) in enumerate(y)
            z[i, j] = sqrt(x^2 + y^2)      
        end
    end
    level = 1.0
    Pc = getcontours(z; level=level)
    R = [norm(p) for p in Pc[1]]

    @test length(Pc)==1 
    @test all(isapprox.(R, level, atol=eps_tol))
end

##
@testset "surface_mass_properties" verbose = true begin
    eps_level = 1e-3    
    for testCase = 1:6
        if testCase==1 # Cube 
            # Mirtich et al. cube quadrilateral faces 
            F, V = cube(20*(3/(2*sqrt(3))))            
            T0_true = 8000.0
            T1_true = Point{3, Float64}(0.0, 0.0, 0.0)
            T2_true = (266666.0+2/3) .* Point{3, Float64}(1.0, 1.0, 1.0)
            TP_true = Point{3, Float64}(0.0, 0.0, 0.0)
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)
            J_true = [533333.0+1/3 0.0 0.0; 0.0 533333.0+1/3 0.0; 0.0 0.0 533333.0+1/3]
        elseif testCase==2 # Cube 
            # Mirtich et al. cube triangular faces 
            F, V = cube(20*(3/(2*sqrt(3))))
            F = quad2tri(F, V)
            T0_true = 8000.0
            T1_true = Point{3, Float64}(0.0, 0.0, 0.0)
            T2_true = (266666.0+2/3) .* Point{3, Float64}(1.0, 1.0, 1.0)
            TP_true = Point{3, Float64}(0.0, 0.0, 0.0)
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)
            J_true = [533333.0+1/3 0.0 0.0; 0.0 533333.0+1/3 0.0; 0.0 0.0 533333.0+1/3]
        elseif testCase==3 # tetrahedron
            # Mirtich et al. tetrahedron example
            V = [Point{3, Float64}(0.0, 0.0, 0.0), 
                 Point{3, Float64}(5.0, 0.0, 0.0), 
                 Point{3, Float64}(0.0, 4.0, 0.0), 
                 Point{3, Float64}(0.0, 0.0, 3.0), ]
            F = [TriangleFace{Int}(3, 2, 1), 
                 TriangleFace{Int}(1, 2, 4), 
                 TriangleFace{Int}(2, 3, 4), 
                 TriangleFace{Int}(3, 1, 4)]         
            T0_true = 10.0
            T1_true = Point{3, Float64}(12.5, 10.0, 7.5)
            T2_true = Point{3, Float64}(25.0, 16.0, 9.0)
            TP_true = Point{3, Float64}(10.0, 6.0, 7.5)
            r_true = Point{3, Float64}(1.25, 1.0, 0.75)
            J_true = [9.37500000000002 2.5 1.8749999999999956; 2.5 12.75 1.5; 1.8749999999999956 1.5 15.375]
        elseif testCase==4 # unit sphere triangulation        
            r = 1.0 # radius
            n = 6 # Number of refinement iterations
            F, V = geosphere(n, r)            
            T0_true = 4/3*π
            T1_true = Point{3, Float64}(0.0, 0.0, 0.0)
            T2_true = (4/15*π) .* Point{3, Float64}(1.0, 1.0, 1.0)
            TP_true = Point{3, Float64}(0.0, 0.0, 0.0)
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)      
            J_true = [8/15*π 0.0 0.0; 0.0 8/15*π 0.0; 0.0 0.0 8/15*π]      
        elseif testCase==5 # unit sphere quadrangulation 
            r = 1.0 # radius
            pointSpacing = r/50.0 # Point spacing
            F, V = quadsphere(r, pointSpacing) 
            V = [v./norm(v) for v in V]
            T0_true = 4/3*π
            T1_true = Point{3, Float64}(0.0, 0.0, 0.0)
            T2_true = (4/15*π) .* Point{3, Float64}(1.0, 1.0, 1.0)
            TP_true = Point{3, Float64}(0.0, 0.0, 0.0)
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)
            J_true = [8/15*π 0.0 0.0; 0.0 8/15*π 0.0; 0.0 0.0 8/15*π]      
        elseif testCase==6 # unit sphere Buckminster-Fuller dome
            r = 1.0 # radius
            n = 7 # Number of refinement iterations
            F, V = geosphere(n, r)
            F, V = meshdual(F, V)
            V = [v./norm(v) for v in V]
            T0_true = 4/3*π
            T1_true = Point{3, Float64}(0.0, 0.0, 0.0)
            T2_true = (4/15*π) .* Point{3, Float64}(1.0, 1.0, 1.0)
            TP_true = Point{3, Float64}(0.0, 0.0, 0.0)
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)
            J_true = [8/15*π 0.0 0.0; 0.0 8/15*π 0.0; 0.0 0.0 8/15*π]      
        end

        ## Compute mass properties         
        r, mass1, T0, T1, T2, TP, J =  surface_mass_properties(F,V)

        # Check against known quantities, deviations are also due to discrete nature of meshes themselves        
        @test isapprox(T0, T0_true, atol=eps_level)
        @test isapprox(T1, T1_true, atol=eps_level)
        @test isapprox(T2, T2_true, atol=eps_level)
        @test isapprox(TP, TP_true, atol=eps_level)        
        @test isapprox(r, r_true, atol=eps_level)
        @test isapprox(tr(J), tr(J_true), atol=eps_level*10)

        # Check use of density
        density = 3.1
        r, mass2, T0, T1, T2, TP, J =  surface_mass_properties(F,V; density=density)
        @test isapprox(mass2, density*mass1, atol=eps_level)

        # Shift and check again 
        p_shift = Point{3, Float64}(-25.6, 37.0, -42.0)
        Vs = [v+p_shift for v in V]
        r, mass1, T0, T1, T2, TP, J =  surface_mass_properties(F, Vs)
        @test isapprox(r, r_true+p_shift, atol=eps_level)
        @test isapprox(tr(J), tr(J_true), atol=eps_level*10)
    end
end

@testset "surface_centre_mass" verbose = true begin
    eps_level = 1e-6    
    for testCase = 1:6
        if testCase==1 # Cube 
            # Mirtich et al. cube quadrilateral faces 
            F, V = cube(20*(3/(2*sqrt(3))))            
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)
        elseif testCase==2 # Cube 
            # Mirtich et al. cube triangular faces 
            F, V = cube(20*(3/(2*sqrt(3))))
            F = quad2tri(F, V)
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)
        elseif testCase==3 # tetrahedron
            # Mirtich et al. tetrahedron example
            V = [Point{3, Float64}(0.0, 0.0, 0.0), 
                Point{3, Float64}(5.0, 0.0, 0.0), 
                Point{3, Float64}(0.0, 4.0, 0.0), 
                Point{3, Float64}(0.0, 0.0, 3.0), ]
            F = [TriangleFace{Int}(3, 2, 1), 
                TriangleFace{Int}(1, 2, 4), 
                TriangleFace{Int}(2, 3, 4), 
                TriangleFace{Int}(3, 1, 4)]        
            r_true = Point{3, Float64}(1.25, 1.0, 0.75)            
        elseif testCase==4 # unit sphere triangulation        
            r = 1.0 # radius
            n = 6 # Number of refinement iterations
            F, V = geosphere(n, r)            
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)            
        elseif testCase==5 # unit sphere quadrangulation 
            r = 1.0 # radius
            pointSpacing = r/50.0 # Point spacing
            F, V = quadsphere(r, pointSpacing) 
            V = [v./norm(v) for v in V]
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)                        
        elseif testCase==6 # unit sphere Buckminster-Fuller dome
            r = 1.0 # radius
            n = 6 # Number of refinement iterations
            F, V = geosphere(n, r)
            F, V = meshdual(F, V)
            V = [v./norm(v) for v in V]
            r_true = Point{3, Float64}(0.0, 0.0, 0.0)                                    
        end

        ## Compute mass properties         
        r =  surface_centre_mass(F,V)
        @test isapprox(r, r_true, atol=eps_level)

        # Test with shift 
        p_shift = Point{3, Float64}(9.3, -23, 37.5)            
        V = [v+p_shift for v in V]
        r =  surface_centre_mass(F,V)
        @test isapprox(r, r_true+p_shift, atol=eps_level)
    end
end

##

@testset "basis2rot" verbose = true begin
    tol_level = eps(Float64)
    β = π/6.0
    e1 = Vec3(1.0, 0.0, 0.0)
    e2 = Vec3(0.0,  cos(β), sin(β))
    e3 = Vec3(0.0, -sin(β), cos(β))
    Q = RotXYZ(β, 0.0, 0.0)

    # Compute rotation matrix from basis vectors
    R = basis2rot(e1, e2, e3)
    @test isa(R, RotMatrix3{Float64})
    @test isapprox(R, Q, atol=tol_level)    
end

@testset "rmf" verbose = true begin
    @testset "Float32" begin
        T = Float32
        tol_level = 100*eps(T)

        nc = 25 # Number of points on guide curve    
        t = range(0.0, pi, nc)
        ff = 3.0 # Frequency of second spiral
        rb = 3.0 # Main spiral radius
        rc = rb/2 # Minor spiral radius
        r = [rb + rc*sin(ff*tt) for tt in t]
        V = [Point{3, T}(r[i]*cos(t[i]), r[i]*sin(t[i]), t[i]+rc*cos(ff*t[i])) for i in eachindex(t)]
        V = evenly_sample(V, nc)

        # The following are optional input parameters 
        spline_order=4
        L = curve_length(V) # Curve length for parameterisation

        # rmf 
        e1, e2, e3 = rmf(V; spline_order=spline_order, L=L)

        @test length(e1) == length(e2) == length(e3) == length(V)
        @test typeof(e1) == typeof(e2) == typeof(e3) == Vector{Vec{3, T}} 
        @test all([(dot(e1, e2)+dot(e2, e3)+dot(e3, e1))<tol_level for (e1, e2, e3) in zip(e1, e2, e3) ])
    end

    @testset "Float64" begin
        T = Float64
        tol_level = 100*eps(T)

        nc = 25 # Number of points on guide curve    
        t = range(0.0, pi, nc)
        ff = 3.0 # Frequency of second spiral
        rb = 3.0 # Main spiral radius
        rc = rb/2 # Minor spiral radius
        r = [rb + rc*sin(ff*tt) for tt in t]
        V = [Point{3, T}(r[i]*cos(t[i]), r[i]*sin(t[i]), t[i]+rc*cos(ff*t[i])) for i in eachindex(t)]
        V = evenly_sample(V, nc)

        # The following are optional input parameters 
        spline_order=4
        L = curve_length(V) # Curve length for parameterisation

        # rmf 
        e1, e2, e3 = rmf(V; spline_order=spline_order, L=L)

        @test length(e1) == length(e2) == length(e3) == length(V)
        @test typeof(e1) == typeof(e2) == typeof(e3) == Vector{Vec{3, T}} 
        @test all([(dot(e1, e2)+dot(e2, e3)+dot(e3, e1))<tol_level for (e1, e2, e3) in zip(e1, e2, e3) ])
    end
end

@testset "sweep" verbose = true begin
    eps_level = 1e-6
    for TV in (Float64, Float32)
        S = string(TV)
        @testset "$S" verbose = true begin
            # Define guide curve
            nc = 25 # Number of points on guide curve
            P = Vector{Point{3, TV}}(undef, 4)
            P[1] = Point{3, TV}(0.0, 0.0, 0.0)
            P[2] = Point{3, TV}(1.0, 0.0, 0.0)
            P[3] = Point{3, TV}(1.0, 1.0, 0.0)
            P[4] = Point{3, TV}(1.0, 1.0, 1.0)
            Vc = nbezier(P, nc) # Get Bezier fit points
            Vc = [vc .* 10 for vc in Vc]
            Vc = evenly_sample(Vc, nc)

            # Define section curves
            np = 20 # Number of section points    
            V1 = circlepoints(2.0, np; dir=:acw)
            V1 = evenly_sample(V1, np)
            Q = RotXYZ(0.0, 0.5*π, 0.0) # Define a rotation tensor using Euler angles
            V1 = [Vc[1]+Q*v for v in V1] # Rotate the coordinates

            @testset "quad" begin
                F, V = sweep(Vc, V1; face_type=:quad, twist_angle=0.0, close_loop=true)
                @test length(F) == (nc-1)*np
                @test isa(F, Vector{QuadFace{Int}})
                @test length(V) == nc*np
                @test isa(V, Vector{Point{3, TV}})
            end

            @testset "tri" begin
                F, V = sweep(Vc, V1; face_type=:tri, twist_angle=pi/3, close_loop=true)
                @test length(F) == (nc-1)*np*2
                @test isa(F, Vector{TriangleFace{Int}})
                @test length(V) == nc*np
                @test isa(V, Vector{Point{3, TV}})
            end
        end
    end
end

@testset "fixsweepbuckle" verbose = true begin
    eps_level = 1e-6
    for TV in (Float64, Float32)
        S = string(TV)
        @testset "$S" verbose = true begin
            function makeKinkyCurve(r, n)
                V = [Point{3, TV}(-10.0, 0.0, 0.0), Point{3, TV}(0.0, 10.0, 0.0), Point{3, TV}(10.0, 0.0, 0.0)]
                V = filletcurve(V; rMax=r, n=50)
                V = evenly_sample(V, n)
            end

            n = 25
            r = 2.0
            V = makeKinkyCurve(r, n)

            e1, e2, e3 = rmf(V; e3_0=Vec{3, TV}(0.0, 0.0, 1.0))
            Q = basis2rot(e1[1], e2[1], e3[1])

            nc = 20
            rc = 7.0
            t = circlerange(nc)
            Vc = [Point{3, TV}(0.0, rc*cos(t), rc*sin(t)) for t in t] # circlepoints(r, nc)
            Vc = [V[1]+Q*v for v in Vc]

            ##

            FC, VC = sweep(V, Vc; spline_order=2)
            CC = repeat(1:length(V), inner=length(Vc))

            function issweepbuckled(VC, V, nc)
                m = length(VC)
                mc = length(V)
                buckled_flag = false
                for i in 1:nc # Start section point index    
                    indCurve = collect(i:nc:m) # Current allong sweep direction curve                 
                    indGuideCurve = collect(1:mc)
                    if buckled_flag == true
                        continue
                    else                               
                        for j in 1:length(indCurve)-1
                            e = indCurve[j:j+1] # Current edge             
                            vec_e  = VC[e[2]]-VC[e[1]]
                            vec_ec = V[indGuideCurve[j+1]]-V[indGuideCurve[j]]                
                            if dot(vec_e, vec_ec)<0.0     
                                buckled_flag = true          
                                return buckled_flag
                            end
                        end
                    end        
                end
                return buckled_flag
            end

            VCn = fixsweepbuckle(VC, V, nc)

            buckled_flag = issweepbuckled(VCn, V, nc)
            @test buckled_flag==false
            @test isa(VCn, Vector{Point{3, TV}})
            @test length(VC) == length(VCn)
        end
    end
end

@testset "import_obj_geom" verbose = true begin
    for testCase = 1:3
        if testCase == 1    
            fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_control_mesh.obj")  
            faces_type = Vector{NgonFace{m, Int} where m}
        elseif testCase == 2
            fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_triangulated.obj")
            faces_type = Vector{TriangleFace{Int}}
        elseif testCase == 3    
            fileName_mesh = joinpath(comododir(), "assets", "obj", "spot_quadrangulated.obj")  
            faces_type = Vector{QuadFace{Int}}          
        end

        ## Loading a mesh
        F, V = import_obj_geom(fileName_mesh)
        
        # Check types
        @test isa(F, faces_type)        
        @test isa(V, Vector{Point{3, Float64}})

        ## Loading a mesh and specify type
        F, V = import_obj_geom(Float32, fileName_mesh)
        
        # Check types
        @test isa(F, faces_type)        
        @test isa(V, Vector{Point{3, Float32}})
    end
end

# # UNCOMMENT TO RUN ALL DEMOS ------------------------------------------------
# if get(ENV, "CI", "false") != "true"
#     @testset "Demos" begin
#         demo_path = joinpath(comododir(), "examples")
#         demos = filter!(startswith("demo"), readdir(demo_path))

#         function rundemo(demo_path, demo)
#             Pkg.activate(demo_path; io = devnull)
#             include(joinpath(demo_path, demo)) # Could also use a temporarily module, similar to SafeTestsets or DelaunayTriangulation.jl's testsets
#             Pkg.activate(joinpath(@__FILE__, ".."); io = devnull)
#         end

#         iStart = 1
#         for i in iStart:length(demos) #demo in demos #foreach(demos) do demo
#             demo=demos[i]
#             println(" ---------------------------")
#             println(" Running demo $i: $demo ")
#             println(" ---------------------------")
#             rundemo(demo_path, demo)
#             sleep(0.5)
#         end
#     end
# else
#     @info "Skipping demo tests on CI"
# end