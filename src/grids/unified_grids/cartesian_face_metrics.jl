# Shared Cartesian potentials. Face differences use the same corner/edge values,
# so their cell divergence cancels by commutation of discrete differences.

@inline function _cartesian_corner_potential(maps, backend, scheme)
    q(t, ξ, η, p) = SVector(maps.x1(t, ξ, η, p), maps.x2(t, ξ, η, p))
    qξ = edge_functions_2d(q, backend, scheme).ϕᵢ₊½
    return edge_functions_2d(qξ, backend, scheme).ϕⱼ₊½
end

@inline function _cartesian_face_vector_2d(Q, axis, t, ξc, ηc, params)
    if axis == 1
        upper = Q(t, ξc, ηc, params)
        lower = Q(t, ξc, ηc - one(ηc), params)
        dq = upper - lower
        return SVector(dq[2], -dq[1])
    else
        right = Q(t, ξc, ηc, params)
        left = Q(t, ξc - one(ξc), ηc, params)
        dq = right - left
        return SVector(-dq[2], dq[1])
    end
end

@kernel function _cartesian_face_vectors_2d_kernel!(conserved, Q, axis, local_cells, global_cells, nhalo, t, params, ::Type{T}) where {T}
    idx = @index(Global, Linear)
    I = local_cells[idx]
    G = global_cells[I]
    ξc = T(G.I[1] - nhalo) + T(0.5)
    ηc = T(G.I[2] - nhalo) + T(0.5)
    conserved[I] = _cartesian_face_vector_2d(Q, axis, t, ξc, ηc, params)
end

# Four-point Gauss-Legendre integration along a unit computational edge.
@inline function _cartesian_edge_rule(::Type{T}) where {T}
    return (
        (T(0.16999052179242813), T(0.32607257743127305)),
        (T(0.4305681557970263), T(0.17392742256872692)),
    )
end

@inline function _cartesian_edge_integral(maps, jacobian, axis, rule, t, ξ, η, ζ, params)
    u = SVector(ξ, η, ζ)
    value = zero(u)
    for (offset, weight) in rule
        lo = setindex(u, u[axis] - offset, axis)
        hi = setindex(u, u[axis] + offset, axis)
        Xlo = SVector(maps.x1(t, lo..., params), maps.x2(t, lo..., params), maps.x3(t, lo..., params))
        Xhi = SVector(maps.x1(t, hi..., params), maps.x2(t, hi..., params), maps.x3(t, hi..., params))
        Flo = jacobian(t, lo..., params)
        Fhi = jacobian(t, hi..., params)
        value += weight * (cross(Xlo, Flo[:, axis]) + cross(Xhi, Fhi[:, axis])) / 2
    end
    return value
end

function _cartesian_edge_potentials(maps, jacobian, backend, scheme, ::Type{T}) where {T}
    rule = _cartesian_edge_rule(T)
    a1(t, ξ, η, ζ, p) = _cartesian_edge_integral(maps, jacobian, 1, rule, t, ξ, η, ζ, p)
    a2(t, ξ, η, ζ, p) = _cartesian_edge_integral(maps, jacobian, 2, rule, t, ξ, η, ζ, p)
    a3(t, ξ, η, ζ, p) = _cartesian_edge_integral(maps, jacobian, 3, rule, t, ξ, η, ζ, p)
    # Reconstruct each line integral from cell-centered transverse lines to
    # its shared computational edge. The integration direction is untouched.
    a1η = edge_functions_3d(a1, backend, scheme).ϕⱼ₊½
    a2ζ = edge_functions_3d(a2, backend, scheme).ϕₖ₊½
    a3ξ = edge_functions_3d(a3, backend, scheme).ϕᵢ₊½
    A1 = edge_functions_3d(a1η, backend, scheme).ϕₖ₊½
    A2 = edge_functions_3d(a2ζ, backend, scheme).ϕᵢ₊½
    A3 = edge_functions_3d(a3ξ, backend, scheme).ϕⱼ₊½
    return (A1, A2, A3)
end

@inline function _cartesian_edge_value(A, axis, t, v, params)
    half = oftype(v[1], 0.5)
    u = SVector(
        v[1] - (axis == 1 ? zero(half) : half),
        v[2] - (axis == 2 ? zero(half) : half),
        v[3] - (axis == 3 ? zero(half) : half)
    )
    return A(t, u..., params)
end

@inline function _cartesian_face_vector_3d(A, axis, t, center, params)
    b = mod1(axis + 1, 3)
    c = mod1(axis + 2, 3)
    half = oftype(center[1], 0.5)
    face = setindex(center, center[axis] + half, axis)
    b_hi = setindex(face, face[b] + half, b)
    b_lo = setindex(face, face[b] - half, b)
    c_hi = setindex(face, face[c] + half, c)
    c_lo = setindex(face, face[c] - half, c)
    return _cartesian_edge_value(A[c], c, t, b_hi, params) -
        _cartesian_edge_value(A[c], c, t, b_lo, params) -
        _cartesian_edge_value(A[b], b, t, c_hi, params) +
        _cartesian_edge_value(A[b], b, t, c_lo, params)
end

@kernel function _cartesian_face_vectors_3d_kernel!(conserved, A, axis, local_cells, global_cells, nhalo, t, params, ::Type{T}) where {T}
    idx = @index(Global, Linear)
    I = local_cells[idx]
    G = global_cells[I]
    center = SVector{3, T}(ntuple(d -> T(G.I[d] - nhalo) + T(0.5), Val(3)))
    conserved[I] = _cartesian_face_vector_3d(A, axis, t, center, params)
end

function _fill_cartesian_faces_2d_cpu!(storage, Q, local_cells, global_cells, nhalo, t, params, ::Type{T}) where {T}
    ni, nj = size(local_cells)
    corner = Array{SVector{2, T}}(undef, ni + 1, nj + 1)
    first_global = first(global_cells).I
    Threads.@threads for idx in eachindex(corner)
        i, j = CartesianIndices(corner)[idx].I
        ξ = T(first_global[1] - nhalo + i - 1) - T(0.5)
        η = T(first_global[2] - nhalo + j - 1) - T(0.5)
        @inbounds corner[idx] = Q(t, ξ, η, params)
    end
    Threads.@threads for idx in eachindex(local_cells)
        I = local_cells[idx]
        i, j = I.I
        @inbounds begin
            dη = corner[i + 1, j + 1] - corner[i + 1, j]
            dξ = corner[i + 1, j + 1] - corner[i, j + 1]
            storage[1].conserved[I] = SVector(dη[2], -dη[1])
            storage[2].conserved[I] = SVector(-dξ[2], dξ[1])
        end
    end
    return nothing
end

@inline function _cartesian_edge_coordinate(I::CartesianIndex{3}, first_global, nhalo, axis, ::Type{T}) where {T}
    return SVector{3, T}(ntuple(d -> T(first_global[d] - nhalo + I[d] - 1) + (d == axis ? T(0.5) : zero(T)), Val(3)))
end

function _fill_cartesian_edge_array!(array, A, axis, first_global, nhalo, t, params, ::Type{T}) where {T}
    indices = CartesianIndices(array)
    Threads.@threads for idx in eachindex(array)
        I = indices[idx]
        v = _cartesian_edge_coordinate(I, first_global, nhalo, axis, T)
        @inbounds array[idx] = _cartesian_edge_value(A, axis, t, v, params)
    end
    return nothing
end

function _fill_cartesian_faces_3d_cpu!(storage, A, local_cells, global_cells, nhalo, t, params, ::Type{T}) where {T}
    ni, nj, nk = size(local_cells)
    A1 = Array{SVector{3, T}}(undef, ni, nj + 1, nk + 1)
    A2 = Array{SVector{3, T}}(undef, ni + 1, nj, nk + 1)
    A3 = Array{SVector{3, T}}(undef, ni + 1, nj + 1, nk)
    first_global = first(global_cells).I
    _fill_cartesian_edge_array!(A1, A[1], 1, first_global, nhalo, t, params, T)
    _fill_cartesian_edge_array!(A2, A[2], 2, first_global, nhalo, t, params, T)
    _fill_cartesian_edge_array!(A3, A[3], 3, first_global, nhalo, t, params, T)
    Threads.@threads for idx in eachindex(local_cells)
        I = local_cells[idx]
        i, j, k = I.I
        @inbounds begin
            storage[1].conserved[I] = A3[i + 1, j + 1, k] - A3[i + 1, j, k] -
                A2[i + 1, j, k + 1] + A2[i + 1, j, k]
            storage[2].conserved[I] = A1[i, j + 1, k + 1] - A1[i, j + 1, k] -
                A3[i + 1, j + 1, k] + A3[i, j + 1, k]
            storage[3].conserved[I] = A2[i + 1, j, k + 1] - A2[i, j, k + 1] -
                A1[i, j + 1, k + 1] + A1[i, j, k + 1]
        end
    end
    return nothing
end

function _fill_cartesian_conserved_faces!(storage, grid, t, params, ::Val{N}, ::Type{T}) where {N, T}
    coordinate_system(grid) isa CartesianCS || return nothing
    basis_trait(grid) isa CartesianBasis || return nothing
    N in (2, 3) || return nothing
    # The explicit AD Thomas-Lombard selector retains its own 3D assembly.
    N == 3 && conserved_metric_scheme(grid) isa ADThomasLombardMetric && return nothing
    selector = conserved_metric_scheme(grid)
    scheme = selector isa ADThomasLombardMetric ? CurvatureCorrectedReconstruction() : selector
    local_cells = grid.iterators.cell.full
    global_cells = grid.iterators.global_domain.cell.full
    if N == 2
        Q = _cartesian_corner_potential(grid.mapping_functions, grid.diff_backend, scheme)
        if grid.backend isa KernelAbstractions.CPU
            _fill_cartesian_faces_2d_cpu!(storage, Q, local_cells, global_cells, grid.nhalo, t, params, T)
        else
            for axis in 1:2
                _cartesian_face_vectors_2d_kernel!(grid.backend)(
                    storage[axis].conserved, Q, axis, local_cells, global_cells, grid.nhalo, t, params, T;
                    ndrange = size(local_cells),
                )
            end
        end
    else
        A = _cartesian_edge_potentials(grid.mapping_functions, grid.metric_functions_cache.forward.jacobian, grid.diff_backend, scheme, T)
        if grid.backend isa KernelAbstractions.CPU
            _fill_cartesian_faces_3d_cpu!(storage, A, local_cells, global_cells, grid.nhalo, t, params, T)
        else
            for axis in 1:3
                _cartesian_face_vectors_3d_kernel!(grid.backend)(
                    storage[axis].conserved, A, axis, local_cells, global_cells, grid.nhalo, t, params, T;
                    ndrange = size(local_cells),
                )
            end
        end
    end
    KernelAbstractions.synchronize(grid.backend)
    return nothing
end
