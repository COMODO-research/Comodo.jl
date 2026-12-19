module Comodo
    # Import required functions and modules from dependency libraries
    using Statistics: mean, Statistics
    using Distances: euclidean, Distances, Euclidean, pairwise, sqeuclidean
    using QuadGK: quadgk, QuadGK
    using StaticArrays: StaticVector, Size, StaticArrays, StaticArraysCore
    using Rotations: RotMatrix3, RotXYZ, rotation_between, AngleAxis, Rotations
    using MarchingCubes 
    using TetGen: tetrahedralize, TetGen
    using BSplineKit: BSplineOrder, BSplineKit
    using DelaunayTriangulation: triangulate, each_solid_triangle, get_points, DelaunayTriangulation
    using GLMakie: Slider, Axis3, Figure, LScene, Keyboard, events, record, set_close_to!, wireframe!, FastShading, poly!, wireframe!, GLMakie
    using LinearAlgebra: cross, norm, dot, eigen, svd, det, normalize, LinearAlgebra
    using GeometryBasics: LineFace, Point, NgonFace, 
                        OffsetInteger, AbstractPoint, Vec, 
                        QuadFace, TriangleFace, faces, 
                                                coordinates, Vec3, GeometryBasics
    import SpecialFunctions
    using SpecialFunctions: erfinv
    using Distributions
    using Contour

    include("functions.jl")

    # Export imported modules for later possible use
    export GeometryBasics
    export Statistics
    export Distances
    export QuadGK
    export StaticArrays
    export Rotations
    export MarchingCubes
    export TetGen
    export BSplineKit
    export DelaunayTriangulation
    export GLMakie
    export LinearAlgebra
    export GeometryBasics
    export SpecialFunctions
    export Distributions

    # Export (finite) element types
    export AbstractElement, TetrahedronElement, PentahedronElement, HexahedronElement, TruncatedoctahedronElement, RhombicdodecahedronElement
    export Tet4, Tet10, Tet15, Hex8, Hex20, Hex27, Penta6, Penta15, Rhombicdodeca14, Truncatedocta24, Tri3, Tri6, Quad8, PolyN

    # Export types/structs
    export ConnectivitySet

    # Export functions
    export comododir, slidercontrol, slider2anim, dirplot, normalplot, AxisGeom
    export elements2indices, hexbox, mindist, dist, lerp
    export gridpoints, gridpoints_equilateral
    export interp_biharmonic_spline, interp_biharmonic, nbezier
    export ind2sub, sub2ind, meshedges, edgelengths
    export gunique, unique_simplices, unique_dict, occursonce
    export subtri, subquad, geosphere,hemisphere,quad2tri
    export icosahedron, tetrahedron, cube, dodecahedron, octahedron, platonicsolid
    export tofaces, topoints, togeometrybasics_mesh
    export triplate, quadplate, subquadsphere, quadsphere, smoothmesh_laplacian, smoothmesh_hc
    export mergevertices, separate_vertices, remove_unused_vertices, remove_unused_vertices!
    export edgecrossproduct, facearea, facenormal, vertexnormal, normalizevector
    export con_edge_face, con_edge_edge, con_face_edge, con_face_face, con_face_face_v, con_vertex_edge, con_vertex_vertex_f
    export con_vertex_face, con_vertex_vertex, con_vertex_simplex, meshconnectivity
    export simplexcenter, vertex2simplexdata, simplex2vertexdata
    export circlepoints, loftlinear, grid2surf, trisurfslice
    export edgeangles, count_edge_face, boundaryedges, boundaryfaces, boundaryfaceindices, edges2curve
    export pointspacingmean, extrudecurve, meshgroup, ray_triangle_intersect
    export distmarch, distseedpoints, seedpoints2mesh
    export mesh_curvature_polynomial, curve_length, evenly_sample, evenly_space, make_geospline
    export invert_faces, invert_faces!, kabsch_rot, sweeploft, revolvecurve
    export batman, tridisc, quaddisc, regiontrimesh, scalesimplex, subcurve, dualclad
    export tet2hex, element2faces, subhex, rhombicdodecahedron, tri2quad
    export tetgenmesh, surfacevolume, tetvolume, extrudefaces, filletcurve
    export squircle, circlerange, edgefaceangles, faceanglesegment, eulerchar
    export rhombicdodecahedronfoam, kelvinfoam, truncatedoctahedron, ntrapezohedron, hexagonaltrapezohedron  #, tetrakaidecahedron
    export mag, indexmap!, indexmap, minp, maxp, spacing2numvertices
    export joingeom, quadbox, tribox, tetbox, pad3, getisosurface
    export stepfunc, perlin_noise, removepoints, inpolygon
    export elementEdges, tet4_tet10, tet4_tet15, penta6_penta15
    export findindexin, hexagonline, hexagongrid, hexagonmesh, fromtomesh, fromtomesh!
    export vectorpair_angle, triangulateboundary, faceinteriorpoint, hexsphere, hexspherehollow, circumcircle, incircle
    export meshplot!, edgeplot!, meshdual
    export delaunay2D, simplicialcomplex, alphacomplex, indices_faces_at_boundary_edges, erodeboundary!, erodetriangulation!
    export rectanglepoints, squarepoints, rectangle, square, pizza
    export cart2bary, bary2cart, barycoord, intriangle
    export spacing2numsteps, pointspacingmax, pointspacingmin, hexcylinder
    export equilateraltriangle, hermiteSegment, subpenta, polycentroid, curve2edges
    export subtri_dual, subtri_dual_local, rhombicdodecahedron2hex, surface_centroid, hexahedronElement, hex2tet
    export triplyperiodicminimal, triplyperiodicminimal_sheet, tpms, tpms_sheet
    export pointsvd, basisGramSchmidt, basisGramSchmidt!, hexvolume
    export isunique, remove_snapped_faces!, facecentroid, faceedgelattice
    export subtri_centre, removethreeconnected, removethreeconnected!
    export tri2quad_merge!, tri2quad_merge_split!, tri2def, polarDecomposition
    export image2voxelmesh, smoothmesh_taubin, inmesh, mesh2bool
    export rand_incircle, rand_oncircle, rand_insphere, rand_onsphere, rand_onsphere_cone
    export cartesianIndexOffset, gradient, mixture_VonMisesFisher, hex8_hex20, hex8_hex27
    export svdRotPerms, surface_svd, surface_align_svd, icp, cylinder, tricylinder, quadcylinder
    export wsdf, cutends, subedge, meshgeodesic, spiralpoints_sphere, spiralpoints_disc    
    export hextube, tettube, tetgen_tube, ngon6_tri6, tri6_ngon6, ngon8_quad8, quad8_ngon8
    export fitplane, hexhemisphere, torus, inmesh_voxels, unused_indices
    export getcontours, import_obj_geom, surface_mass_properties, surface_centre_mass
    export basis2rot, central_tangent, rmf, sweep, fixsweepbuckle
end # module

#= 
   Copyright 2024-2026 Kevin Mattheus Moerman

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
=#