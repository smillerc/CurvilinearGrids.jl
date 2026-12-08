# Fresh-process benchmark; see check_corner_potential.jl for the LOAD_PATH setup.
# Usage: julia --threads=4 benchmark_3d_unequal.jl METHOD CELLS_PER_AXIS
# METHOD is ad, ad_thomas_lombard, prototype, or meg6.
using CurvilinearGrids
using Printf

include("corner_potential.jl")
using .CornerPotentialPrototype: apply_corner_potential!
const GT = CurvilinearGrids.GridTypes

# The existing wavy-grid dimensions and amplitudes, with unequal cycles per
# axis: one in xi, two in eta, and three in zeta over the physical domain.
function wavy_x(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return -6 + 12a + 0.2sinpi(4b) * sinpi(6c)
end
function wavy_y(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return -6 + 12b + 0.4sinpi(6c) * sinpi(2a)
end
function wavy_z(t, i, j, k, p)
    a, b, c = (i - 1) / p.n, (j - 1) / p.n, (k - 1) / p.n
    return -6 + 12c + 0.6sinpi(2a) * sinpi(4b)
end

function mapped_nodes(n, nhalo)
    dims = (n + 1 + 2nhalo, n + 1 + 2nhalo, n + 1 + 2nhalo)
    x, y, z = ntuple(_ -> Array{Float64}(undef, dims), 3)
    params = (; n)
    Threads.@threads for k in axes(x, 3)
        for j in axes(x, 2), i in axes(x, 1)
            ξ, η, ζ = Float64(i - nhalo), Float64(j - nhalo), Float64(k - nhalo)
            x[i, j, k] = wavy_x(0.0, ξ, η, ζ, params)
            y[i, j, k] = wavy_y(0.0, ξ, η, ζ, params)
            z[i, j, k] = wavy_z(0.0, ξ, η, ζ, params)
        end
    end
    return x, y, z
end

function build_grid(method, n, nhalo)
    if method == "meg6"
        x, y, z = mapped_nodes(n, nhalo)
        return CurvilinearGrid3D(x, y, z, :MEG6; halo_coords_included = true)
    end
    scheme = method == "ad_thomas_lombard" ? ADThomasLombardMetric() : CurvatureCorrectedReconstruction()
    grid = MappedGrid(wavy_x, wavy_y, wavy_z, (; n), (n, n, n), nhalo; conserved_metric_scheme = scheme)
    method == "prototype" && apply_corner_potential!(grid)
    return grid
end

# Validation runs after the construction timer. The residual is the cell face
# difference of the active rows; division by J is a separate reported measure.
function validation(grid, legacy)
    dom = grid.iterators.cell.domain
    faces = legacy ? grid.edge_metrics : face_metrics(grid)
    residual = GT.gcl(faces, dom)
    volume = legacy ? grid.cell_center_metrics.J : cell_metrics(grid).forward
    raw, scaled, min_j = 0.0, 0.0, Inf
    for I in dom
        J = legacy ? volume[I] : volume[I].J
        min_j = min(min_j, J)
        for component in eachindex(residual)
            value = abs(residual[component][I])
            raw = max(raw, value)
            scaled = max(scaled, value / abs(J))
        end
    end
    return (; raw, scaled, min_j)
end

function main()
    length(ARGS) == 2 || error("Expected METHOD and CELLS_PER_AXIS")
    method = ARGS[1]
    method in ("ad", "ad_thomas_lombard", "prototype", "meg6") || error("Unknown method: $method")
    n = parse(Int, ARGS[2])
    n > 0 || error("CELLS_PER_AXIS must be positive")
    nhalo = 5
    println("method=$method n=$n physical_cells=$(n^3) halo=$nhalo threads=$(Threads.nthreads()) Julia=$VERSION")
    flush(stdout)

    result = @timed build_grid(method, n, nhalo)
    @printf(
        "construction_s=%.9f allocated_bytes=%d gc_s=%.9f compile_s=%.9f recompile_s=%.9f\n",
        result.time, result.bytes, result.gctime, result.compile_time, result.recompile_time
    )
    flush(stdout)

    report = validation(result.value, method == "meg6")
    @printf("gcl_max=%.12e gcl_over_j_max=%.12e min_j=%.12e\n", report.raw, report.scaled, report.min_j)
    report.min_j > 0 || error("The test mapping is not positively oriented")
    flush(stdout)
    return nothing
end

main()
