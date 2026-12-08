module CornerPotentialPrototype

using CurvilinearGrids
using ForwardDiff
using KernelAbstractions: CPU, get_backend
using LinearAlgebra: cross
using StaticArrays: SVector

const GT = CurvilinearGrids.GridTypes

"""
    apply_corner_potential!(grid)

Experimentally replace the conserved face vectors of a CPU Cartesian
`MappedGrid`. Call again after refreshing the face metrics.

In 2D, Q = I_xi I_eta q uses the grid's existing reconstruction, and the
face vectors are (delta_eta Qy, -delta_eta Qx) and
(-delta_xi Qy, delta_xi Qx).

In 3D, A_a is the shared edge integral of (X cross dX)/2. Four-point Gaussian
quadrature integrates the mapped edge, using first-order ForwardDiff. The
face vectors are the cyclic differences S_a = delta_b A_c - delta_c A_b.
Thus the cell divergence of S cancels by commuting differences. The 3D rule
integrates the actual mapped edges; it is not the 2D interpolation rule
extended to three dimensions. Neither rule changes point metrics or retained
face forward/inverse metrics.
"""
function apply_corner_potential!(grid::MappedGrid{N, T}) where {N, T}
    N in (2, 3) || throw(ArgumentError("Only 2D and 3D are supported"))
    coordinate_system(grid) isa CartesianCS || throw(ArgumentError("Cartesian coordinates required"))
    basis_trait(grid) isa CartesianBasis || throw(ArgumentError("Cartesian basis required"))
    get_backend(grid.node_coordinates[1]) isa CPU || throw(ArgumentError("CPU storage required"))
    grid.diff_backend isa GT.DifferentiationInterface.AutoForwardDiff ||
        throw(ArgumentError("AutoForwardDiff required"))
    (!isnothing(grid.metric_caches) && grid.metric_caches.face.mode !== :off) ||
        throw(ArgumentError("Face metric caching required"))
    return apply_potentials!(grid, Val(N), T)
end

function replace_row!(storage, axis, I, row)
    storage.conserved[I] = row
    return nothing
end

function apply_potentials!(grid, ::Val{2}, ::Type{T}) where {T}
    scheme = grid.conserved_metric_scheme
    if scheme isa GT.ADThomasLombardMetric
        scheme = GT.CurvatureCorrectedReconstruction()
    end
    fx, fy = grid.mapping_functions.x1, grid.mapping_functions.x2
    ix, _ = GT.edge_functions_2d(fx, grid.diff_backend, scheme)
    iy, _ = GT.edge_functions_2d(fy, grid.diff_backend, scheme)
    _, qx = GT.edge_functions_2d(ix, grid.diff_backend, scheme)
    _, qy = GT.edge_functions_2d(iy, grid.diff_backend, scheme)

    dims = size(grid.iterators.cell.full)
    potential = Array{SVector{2, T}}(undef, dims .+ 1)
    first_global = first(grid.iterators.global_domain.cell.full)
    origin = ntuple(d -> T(first_global[d] - grid.nhalo) - T(0.5), 2)
    t, p = grid.state[].t, grid.state[].params
    for I in CartesianIndices(potential)
        ξ, η = ntuple(d -> origin[d] + I[d] - 1, 2)
        potential[I] = SVector{2, T}(qx(t, ξ, η, p), qy(t, ξ, η, p))
    end

    faces = face_metrics(grid)
    for I in CartesianIndices(dims)
        i, j = Tuple(I)
        dη = potential[i + 1, j + 1] - potential[i + 1, j]
        dξ = potential[i + 1, j + 1] - potential[i, j + 1]
        replace_row!(faces[1], 1, I, SVector(dη[2], -dη[1]))
        replace_row!(faces[2], 2, I, SVector(-dξ[2], dξ[1]))
    end
    return nothing
end

# Four-point Gauss-Legendre on [0, 1]; exact for degree-seven integrands.
function gauss4(::Type{T}) where {T}
    a = sqrt((T(3) + T(2) * sqrt(T(6) / T(5))) / T(7))
    b = sqrt((T(3) - T(2) * sqrt(T(6) / T(5))) / T(7))
    wa = (T(18) - sqrt(T(30))) / T(72)
    wb = (T(18) + sqrt(T(30))) / T(72)
    half = T(0.5)
    return (
        (half * (1 - a), wa), (half * (1 - b), wb),
        (half * (1 + b), wb), (half * (1 + a), wa),
    )
end

function edge_integral(mapping, t, p, start, axis, ::Type{T}) where {T}
    function position(s)
        q = ntuple(d -> start[d] + (d == axis ? s : zero(s)), 3)
        return SVector(
            mapping.x1(t, q..., p), mapping.x2(t, q..., p),
            mapping.x3(t, q..., p)
        )
    end
    result = zero(SVector{3, T})
    for (s, w) in gauss4(T)
        tag = typeof(ForwardDiff.Tag(position, T))
        dual = ForwardDiff.Dual{tag}(s, one(T))
        Xdual = position(dual)
        X = GT._dual_value_for_tag(tag, Xdual)
        tangent = GT._dual_derivative_for_tag(tag, Xdual)
        result += (w / T(2)) * cross(X, tangent)
    end
    return result
end

function apply_potentials!(grid, ::Val{3}, ::Type{T}) where {T}
    dims = size(grid.iterators.cell.full)
    first_global = first(grid.iterators.global_domain.cell.full)
    origin = ntuple(d -> T(first_global[d] - grid.nhalo), 3)
    t, p = grid.state[].t, grid.state[].params
    edges = ntuple(3) do axis
        edge_dims = ntuple(d -> dims[d] + (d == axis ? 0 : 1), 3)
        potential = Array{SVector{3, T}}(undef, edge_dims)
        for I in CartesianIndices(potential)
            start = SVector{3, T}(ntuple(d -> origin[d] + I[d] - 1, 3))
            potential[I] = edge_integral(grid.mapping_functions, t, p, start, axis, T)
        end
        potential
    end

    faces = face_metrics(grid)
    for I in CartesianIndices(dims), axis in 1:3
        b, c = mod1(axis + 1, 3), mod1(axis + 2, 3)
        ea = CartesianIndex(ntuple(d -> Int(d == axis), 3))
        eb = CartesianIndex(ntuple(d -> Int(d == b), 3))
        ec = CartesianIndex(ntuple(d -> Int(d == c), 3))
        origin_face = I + ea
        row = (edges[c][origin_face + eb] - edges[c][origin_face]) -
            (edges[b][origin_face + ec] - edges[b][origin_face])
        replace_row!(faces[axis], axis, I, row)
    end
    return nothing
end

end # module
