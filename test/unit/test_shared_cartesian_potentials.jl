# Shared corner and edge potentials must close the cell divergence. Affine
# maps give an independent exact face-vector oracle in physical components.
@testset "Shared Cartesian face potentials" begin
    cpu = CPU()
    for T in (Float32, Float64)
        x2(t, ξ, η, p) = T(0.7) * ξ + T(0.08) * η + t * T(0.02) * η^2
        y2(t, ξ, η, p) = T(0.04) * ξ + T(1.1) * η
        x3(t, ξ, η, ζ, p) = T(0.7) * ξ + T(0.08) * η + T(0.02) * ζ
        y3(t, ξ, η, ζ, p) = T(0.04) * ξ + T(1.1) * η + T(0.03) * ζ
        z3(t, ξ, η, ζ, p) = T(0.02) * ξ + T(0.07) * η + T(0.8) * ζ
        columns = (
            SVector(T(0.7), T(0.04), T(0.02)),
            SVector(T(0.08), T(1.1), T(0.07)),
            SVector(T(0.02), T(0.03), T(0.8)),
        )
        for scheme in (EndpointAverageReconstruction(), GradientCorrectedReconstruction(), CurvatureCorrectedReconstruction())
            grid2 = MappedGrid(x2, y2, (;), (4, 4), 2; backend = cpu, T, t = zero(T), conserved_metric_scheme = scheme)
            grid3 = MappedGrid(x3, y3, z3, (;), (3, 3, 3), 2; backend = cpu, T, conserved_metric_scheme = scheme)
            for grid in (grid2, grid3)
                domain = grid.iterators.cell.domain
                residual = CurvilinearGrids.GridTypes.gcl(face_metrics(grid), domain)
                scale = maximum(norm, (face_metrics(grid)[axis].conserved[first(domain)] for axis in 1:ndims(domain)))
                for component in residual
                    @test maximum(abs, component[domain]) <= 64eps(T) * scale
                end
                for axis in 1:ndims(domain)
                    @test eltype(face_metrics(grid)[axis].conserved) === SVector{ndims(domain), T}
                    @test all(all(isfinite, v) for v in face_metrics(grid)[axis].conserved)
                end
            end
            I = first(grid3.iterators.cell.domain)
            for axis in 1:3
                b, c = mod1(axis + 1, 3), mod1(axis + 2, 3)
                expected = cross(columns[b], columns[c])
                actual = face_metrics(grid3)[axis].conserved[I]
                @test norm(actual - expected) <= 64eps(T) * norm(expected)
            end
            before = face_metrics(grid2)[1].conserved[first(grid2.iterators.cell.domain)]
            update!(grid2, one(T))
            after = face_metrics(grid2)[1].conserved[first(grid2.iterators.cell.domain)]
            @test norm(after - before) > T(0.01)
            domain = grid2.iterators.cell.domain
            residual = CurvilinearGrids.GridTypes.gcl(face_metrics(grid2), domain)
            @test maximum(abs, residual[1][domain]) <= 64eps(T) * norm(after)
        end
        if T === Float64
            ad_grid = MappedGrid(
                x3, y3, z3, (;), (3, 3, 3), 2;
                backend = cpu, T, conserved_metric_scheme = ADThomasLombardMetric()
            )
            I = first(ad_grid.iterators.cell.domain)
            for axis in 1:3
                b, c = mod1(axis + 1, 3), mod1(axis + 2, 3)
                expected = cross(columns[b], columns[c])
                @test norm(face_metrics(ad_grid)[axis].conserved[I] - expected) <=
                    64eps(T) * norm(expected)
            end

            full = MappedGrid(x3, y3, z3, (;), (4, 4, 4), 2; backend = cpu, T)
            part = local_grid(full, CartesianIndices((2:3, 2:3, 2:3)))
            for axis in 1:3, I in part.iterators.cell.domain
                global_index = part.iterators.global_domain.cell.full[I]
                @test face_metrics(part)[axis].conserved[I] ≈
                    face_metrics(full)[axis].conserved[global_index] atol = 64eps(T)
            end

            nodes = full.node_coordinates
            discrete = DiscreteGrid(nodes..., 2; backend = cpu, T, halo_coords_included = true)
            domain = discrete.iterators.cell.domain
            for axis in 1:3
                expected = cross(columns[mod1(axis + 1, 3)], columns[mod1(axis + 2, 3)])
                @test norm(face_metrics(discrete)[axis].conserved[first(domain)] - expected) <=
                    64eps(T) * norm(expected)
            end
            residual = CurvilinearGrids.GridTypes.gcl(face_metrics(discrete), domain)
            @test all(maximum(abs, component[domain]) <= 64eps(T) for component in residual)
        end
    end
end

# Intent: Check face accuracy for a smooth, nonaffine Cartesian map.
# Oracle: In 2D, the exact face vector is the rotated difference of the two
# mapped face endpoints. Refinement must approach the second-order face limit.
# Budget: CPU, Float64, at most 96^2 cells.
@testset "Shared Cartesian face accuracy under refinement" begin
    curved_x(t, ξ, η, p) = (ξ - 1) / p.n +
        0.03sinpi(2(ξ - 1) / p.n) * sinpi(2(η - 1) / p.n)
    curved_y(t, ξ, η, p) = (η - 1) / p.n +
        0.02cospi(2(ξ - 1) / p.n) * sinpi(2(η - 1) / p.n)

    errors = map((24, 48, 96)) do n
        nhalo = 3
        params = (; n)
        grid = MappedGrid(curved_x, curved_y, params, (n, n), nhalo; backend = CPU())
        I = CartesianIndex(n ÷ 4 + nhalo, n ÷ 3 + nhalo)
        ξ = I[1] - nhalo + 1
        η = I[2] - nhalo
        exact = SVector(
            curved_y(0, ξ, η + 1, params) - curved_y(0, ξ, η, params),
            curved_x(0, ξ, η, params) - curved_x(0, ξ, η + 1, params),
        )
        actual = face_metrics(grid)[1].conserved[I]
        norm(actual - exact) / norm(exact)
    end

    @test errors[2] < errors[1]
    @test errors[3] < 2.0^(-1.8) * errors[2]
end
