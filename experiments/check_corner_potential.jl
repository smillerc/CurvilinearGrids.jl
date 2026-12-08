# Run from the workspace root, with the prepared development and test environments:
# JULIA_DEPOT_PATH=$PWD/depot \
# JULIA_LOAD_PATH=$PWD/depot/environments/symmetry-debug:$PWD/code/CurvilinearGrids:$PWD/depot/environments/test-dependencies:@stdlib \
# POCL_CACHE_DIR=/tmp/cyg-corner-pocl julia code/CurvilinearGrids/experiments/check_corner_potential.jl
using CurvilinearGrids
using LinearAlgebra: cross, norm
using Printf
using StaticArrays: SVector
using Test

include("corner_potential.jl")
using .CornerPotentialPrototype: apply_corner_potential!
const GT = CurvilinearGrids.GridTypes

function mms_x(t, i, j, p)
    a, b = (i - 1) / p.n, (j - 1) / p.n
    return 0.2 + 0.8a + 0.04sinpi(a) * sinpi(2b)
end
function mms_y(t, i, j, p)
    a, b = (i - 1) / p.n, (j - 1) / p.n
    return -0.3 + 0.9b + 0.03cospi(a) * sinpi(b) * sinpi(2a)
end

warp(a, b, c) = sinpi(2a) * sinpi(2b) * sinpi(2c)
function coupled_x(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return a + 0.03warp(a, b, c)
end
function coupled_y(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return b - 0.025warp(a, b, c)
end
function coupled_z(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return c + 0.02warp(a, b, c)
end

function asymmetric_x(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return a + 0.04sinpi(2a) * sinpi(2b) * cospi(2c)
end
function asymmetric_y(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return b + 0.03cospi(2a) * sinpi(2b) * sinpi(2c)
end
function asymmetric_z(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return c + 0.02sinpi(2a) * cospi(2b) * sinpi(2c)
end

# Exactly the mapping from the "Wavy MappedGrid3D" package test.
function wavy_x(t, i, j, k, p)
    h = 12 / p.n
    return -6 + h * (i - 1) + 0.2sinpi(0.5 * (j - 1) * h) * sinpi(0.5 * (k - 1) * h)
end
function wavy_y(t, i, j, k, p)
    h = 12 / p.n
    return -6 + h * (j - 1) + 0.4sinpi(0.5 * (k - 1) * h) * sinpi(0.5 * (i - 1) * h)
end
function wavy_z(t, i, j, k, p)
    h = 12 / p.n
    return -6 + h * (k - 1) + 0.6sinpi(0.5 * (i - 1) * h) * sinpi(0.5 * (j - 1) * h)
end

# The package's spherical-wedge test maps to Cartesian x, y, z.
function wedge_x(t, i, j, k, p)
    r = 1 + 3 * (i - 1) / p.n
    θ = pi / 2 - deg2rad(5) + deg2rad(10) * (j - 1) / p.n
    ϕ = -deg2rad(10) + deg2rad(20) * (k - 1) / p.n
    return r * sin(θ) * cos(ϕ)
end
function wedge_y(t, i, j, k, p)
    r = 1 + 3 * (i - 1) / p.n
    θ = pi / 2 - deg2rad(5) + deg2rad(10) * (j - 1) / p.n
    ϕ = -deg2rad(10) + deg2rad(20) * (k - 1) / p.n
    return r * sin(θ) * sin(ϕ)
end
function wedge_z(t, i, j, k, p)
    r = 1 + 3 * (i - 1) / p.n
    θ = pi / 2 - deg2rad(5) + deg2rad(10) * (j - 1) / p.n
    return r * cos(θ)
end

function gcl_errors(grid; legacy = false)
    domain = grid.iterators.cell.domain
    faces = legacy ? grid.edge_metrics : face_metrics(grid)
    residuals = GT.gcl(faces, domain)
    component = map(a -> maximum(abs, a[domain]), residuals)
    volume = legacy ? grid.cell_center_metrics.J : cell_metrics(grid).forward
    scaled = maximum(domain) do I
        J = legacy ? volume[I] : volume[I].J
        maximum(abs(a[I] / J) for a in residuals)
    end
    return (; component, max = maximum(component), scaled)
end

function preservation_snapshot(grid)
    faces = face_metrics(grid)
    return (
        cell = map(copy, cell_metrics(grid)),
        forward = map(f -> copy(f.forward), faces),
        inverse = map(f -> copy(f.inverse), faces),
        conserved = map(f -> copy(f.conserved), faces),
    )
end

function check_preserved(grid, before)
    faces = face_metrics(grid)
    @test isequal(before.cell, cell_metrics(grid))
    for axis in eachindex(faces)
        @test isequal(before.forward[axis], faces[axis].forward)
        @test isequal(before.inverse[axis], faces[axis].inverse)
    end
    return
end

function check_flux_geometry(grid)
    domain = grid.iterators.cell.domain
    faces = face_metrics(grid)
    names = ((:ilo, :ihi), (:jlo, :jhi), (:klo, :khi))
    for I in (first(domain), last(domain)), axis in eachindex(faces), side in 1:2
        shift = CartesianIndex(ntuple(d -> Int(side == 1 && d == axis), length(faces)))
        stored = faces[axis].conserved[I - shift]
        expected = (side == 1 ? -1 : 1) .* stored
        @test face_flux_geometry(grid, I, names[axis][side]).metric_vector == expected
    end
    return
end

function reference_mms_face(I, axis, nh, p)
    ξ, η = I[1] - nh + 0.5, I[2] - nh + 0.5
    if axis == 1
        ξ += 0.5
        return SVector(
            mms_y(0.0, ξ, η + 0.5, p) - mms_y(0.0, ξ, η - 0.5, p),
            mms_x(0.0, ξ, η - 0.5, p) - mms_x(0.0, ξ, η + 0.5, p)
        )
    end
    η += 0.5
    return SVector(
        mms_y(0.0, ξ - 0.5, η, p) - mms_y(0.0, ξ + 0.5, η, p),
        mms_x(0.0, ξ + 0.5, η, p) - mms_x(0.0, ξ - 0.5, η, p)
    )
end

# Exact surface integrals for X = (a,b,c) + v*sin(2pi*a)*sin(2pi*b)*sin(2pi*c).
# Integrating its analytic cofactor avoids using the prototype's edge integral.
function reference_coupled_face(I, axis, nh, p)
    b, c = mod1(axis + 1, 3), mod1(axis + 2, 3)
    lo = SVector{3}(ntuple(d -> (I[d] - nh - 1) / p.n, 3))
    hi = lo .+ 1 / p.n
    unit(d) = SVector{3}(ntuple(j -> Float64(j == d), 3))
    v = SVector(0.03, -0.025, 0.02)
    sfixed = sinpi(2hi[axis])
    ds(d) = sinpi(2hi[d]) - sinpi(2lo[d])
    isin(d) = (cospi(2lo[d]) - cospi(2hi[d])) / (2pi)
    return cross(unit(b), unit(c)) / p.n^2 +
        cross(v, unit(c)) * (sfixed * ds(b) * isin(c)) +
        cross(unit(b), v) * (sfixed * isin(b) * ds(c))
end

# Independent eight-point surface quadrature of the analytic cofactor.
const GAUSS8 = (
    (-0.9602898564975363, 0.1012285362903763),
    (-0.7966664774136267, 0.2223810344533745),
    (-0.525532409916329, 0.3137066458778873),
    (-0.1834346424956498, 0.362683783378362),
    (0.1834346424956498, 0.362683783378362),
    (0.525532409916329, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745),
    (0.9602898564975363, 0.1012285362903763),
)

function asymmetric_derivatives(a, b, c)
    sa, sb, sc = sinpi(2a), sinpi(2b), sinpi(2c)
    ca, cb, cc = cospi(2a), cospi(2b), cospi(2c)
    return (
        SVector(1 + 0.08pi * ca * sb * cc, -0.06pi * sa * sb * sc, 0.04pi * ca * cb * sc),
        SVector(0.08pi * sa * cb * cc, 1 + 0.06pi * ca * cb * sc, -0.04pi * sa * sb * sc),
        SVector(-0.08pi * sa * sb * sc, 0.06pi * ca * sb * cc, 1 + 0.04pi * sa * cb * cc),
    )
end

function reference_asymmetric_face(I, axis, nh, p)
    b, c = mod1(axis + 1, 3), mod1(axis + 2, 3)
    lo = ntuple(d -> (I[d] - nh - 1) / p.n, 3)
    result = zero(SVector{3, Float64})
    for (u, wu) in GAUSS8, (v, wv) in GAUSS8
        q = ntuple(3) do d
            offset = d == axis ? 1.0 : d == b ? (1 + u) / 2 : (1 + v) / 2
            lo[d] + offset / p.n
        end
        deriv = asymmetric_derivatives(q...)
        result += (wu * wv / (4p.n^2)) * cross(deriv[b], deriv[c])
    end
    return result
end

function face_error(grid, reference)
    faces, domain = face_metrics(grid), grid.iterators.cell.domain
    error, scale = 0.0, 0.0
    for I in domain, axis in eachindex(faces)
        value = faces[axis].conserved[I]
        global_I = grid.iterators.global_domain.cell.full[I]
        exact = reference(global_I, axis, grid.nhalo, grid.state[].params)
        error = max(error, norm(value - exact))
        scale = max(scale, norm(exact))
    end
    return error / scale
end

function check_reconstruction_selectors()
    for scheme in (EndpointAverageReconstruction(), GradientCorrectedReconstruction())
        grid = MappedGrid(mms_x, mms_y, (; n = 8), (8, 8), 5; conserved_metric_scheme = scheme)
        before = preservation_snapshot(grid)
        apply_corner_potential!(grid)
        check_preserved(grid, before)
        check_flux_geometry(grid)
        @test gcl_errors(grid).max < 1.0e-13
    end
    uncached = MappedGrid(mms_x, mms_y, (; n = 8), (8, 8), 5; cache_mode = :off, compute_metrics = false)
    @test_throws ArgumentError apply_corner_potential!(uncached)
    return
end

function check_localized_3d()
    global_cells = CartesianIndices((9:16, 11:19, 12:21))
    grid = MappedGrid(
        asymmetric_x, asymmetric_y, asymmetric_z, (; n = 32), size(global_cells), 5;
        global_cell_indices = global_cells,
    )
    before = preservation_snapshot(grid)
    apply_corner_potential!(grid)
    check_preserved(grid, before)
    check_flux_geometry(grid)
    @test gcl_errors(grid).max < 1.0e-13
    return @test face_error(grid, reference_asymmetric_face) < 1.0e-8
end

function run_2d(n)
    grid = MappedGrid(mms_x, mms_y, (; n), (n, n), 5)
    before = preservation_snapshot(grid)
    apply_corner_potential!(grid)
    check_preserved(grid, before)
    check_flux_geometry(grid)
    err = gcl_errors(grid)
    relative = face_error(grid, reference_mms_face)
    @printf("2D MMS %d corner_gcl=%.6e corner_face_relative=%.6e\n", n, err.max, relative)
    flush(stdout)
    @test err.max < 1.0e-13
    return relative
end

function run_3d(name, mapping, n; reference = nothing, scheme = CurvatureCorrectedReconstruction())
    p = (; n)
    grid = MappedGrid(mapping..., p, (n, n, n), 5; conserved_metric_scheme = scheme)
    ad = gcl_errors(grid)
    ad_face = isnothing(reference) ? NaN : face_error(grid, reference)
    legacy = CurvilinearGrid3D(map(copy, grid.node_coordinates)..., :MEG6; halo_coords_included = true)
    @test legacy.iterators.cell.domain == grid.iterators.cell.domain
    meg = gcl_errors(legacy; legacy = true)
    before = preservation_snapshot(grid)
    apply_corner_potential!(grid)
    check_preserved(grid, before)
    check_flux_geometry(grid)
    corner = gcl_errors(grid)
    corner_face = isnothing(reference) ? NaN : face_error(grid, reference)
    @printf("3D %-10s n=%d AD=%.6e prototype=%.6e MEG6=%.6e\n", name, n, ad.max, corner.max, meg.max)
    @printf("   components AD=%s prototype=%s MEG6=%s\n", ad.component, corner.component, meg.component)
    @printf("   /J AD=%.6e prototype=%.6e MEG6=%.6e\n", ad.scaled, corner.scaled, meg.scaled)
    @printf("   face_relative AD=%.6e prototype=%.6e\n", ad_face, corner_face)
    flush(stdout)
    @test corner.max < 1.0e-13
    if !isnothing(reference)
        @test corner_face < 1.0e-8
    end
    return (; ad, corner, meg, ad_face, corner_face)
end

function check_ad_thomas_lombard()
    n = 4
    grid = MappedGrid(
        asymmetric_x, asymmetric_y, asymmetric_z, (; n), (n, n, n), 5;
        conserved_metric_scheme = ADThomasLombardMetric(),
    )
    ad_tl = gcl_errors(grid)
    before = preservation_snapshot(grid)
    apply_corner_potential!(grid)
    check_preserved(grid, before)
    check_flux_geometry(grid)
    prototype = gcl_errors(grid)
    @printf("3D AD-Thomas-Lombard n=%d AD=%.6e prototype=%.6e\n", n, ad_tl.max, prototype.max)
    flush(stdout)
    @test ad_tl.max < 1.0e-12
    @test prototype.max < 1.0e-13
    return nothing
end

@testset "Cartesian corner-potential prototype" begin
    check_reconstruction_selectors()
    errors2 = map(run_2d, (12, 24, 48))
    @test log2(errors2[1] / errors2[2]) > 1.8
    @test log2(errors2[2] / errors2[3]) > 1.8
    sizes = parse.(Int, split(get(ENV, "CORNER_3D_SIZES", "12,24,48"), ','))
    results = map(sizes) do n
        run_3d("coupled", (coupled_x, coupled_y, coupled_z), n; reference = reference_coupled_face)
    end
    if length(results) > 1
        @test results[end].corner_face < results[1].corner_face
    end
    for n in (12, 24)
        run_3d(
            "asymmetric", (asymmetric_x, asymmetric_y, asymmetric_z), n;
            reference = reference_asymmetric_face
        )
    end
    check_localized_3d()
    check_ad_thomas_lombard()
    n = parse(Int, get(ENV, "CORNER_WAVY_SIZE", "41"))
    wavy = run_3d("test-wavy", (wavy_x, wavy_y, wavy_z), n)
    if n == 41
        @test wavy.ad.max < 1.0e-14
        @test wavy.corner.max < 1.0e-14
    end
    wedge_n = parse(Int, get(ENV, "CORNER_WEDGE_SIZE", "40"))
    wedge = run_3d(
        "test-wedge", (wedge_x, wedge_y, wedge_z), wedge_n;
        scheme = EndpointAverageReconstruction(),
    )
    if wedge_n == 40
        @test wedge.ad.max < 1.0e-14
        @test wedge.corner.max < 1.0e-14
    end
end
