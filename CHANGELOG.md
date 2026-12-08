# Changelog

## v0.15.0 - 2026-12-08

- Build Cartesian 2D and 3D conserved face vectors from shared corner and edge potentials. Retain the explicit 3D AD Thomas-Lombard selector and weighted-coordinate formulas.
- Store one `SVector` per conserved face. Keep full forward and inverse matrices, and write conserved VTK fields as vectors.
- Preserve the selected conserved metric scheme when localizing a `MappedGrid`.

## v0.14.0 - 2026-11-23

- Add `OrthogonalMapping`, axis-vector `DiscreteGrid` constructors, and `orthogonal_geometry(grid)` for solver dispatch.
- Default mapped and discrete grids to `CartesianCS()`. Replace explicit `CurvilinearCS()` and its dispatch signatures with `CartesianCS()`. Mapped HDF5 files with the historical tag read as Cartesian. Discrete HDF5 files store full node arrays, so a multidimensional grid reconstructed from them uses `GeneralGeometry()`.

## v0.13.7 - 2026-11-18

- Fix multiblock face-normal validation.

## v0.13.6 - 2026-10-28

- Support KernelAbstractions 0.10.3 with native CPU grid and metric construction.

## v0.13.5 - 2026-10-15

- Corrected spherical 3D orthogonal-grid azimuthal face areas to use the polar-angle interval instead of the cosine difference.
- Improved spherical 3D orthogonal-grid radial face-area accuracy near the poles by using a stable polar-angle factor.
- Added HDF5 coordinate serialization and reconstruction for 1D, 2D, and 3D unified orthogonal grids, including Cartesian, cylindrical, axisymmetric, and spherical coordinate systems.

## v0.13.0 - 2026-06-10

- Added `EndpointAverageReconstruction`, `GradientCorrectedReconstruction`, `CurvatureCorrectedReconstruction` options for mapped metric reconstruction at cell faces.
- Public scalar index-planning API for oriented multi-block interfaces: `interface_index_plan` returns ordered source-to-target Cartesian index pairs for both interface directions, including permutation, flip, halo-depth, and optional valid-domain filtering.
- Multi-block scalar interface exchange now shares its oriented layer-mapping logic with `interface_index_plan`, so solver and MPI layers can reuse the same index plan instead of duplicating flip/permutation handling.

## v0.12.4 - 2026-05-12

- Internal `_orthogonal_grid_from_faces` construction helper for rebuilding orthogonal grids from face coordinates.
- Refined unified-grid API internals around orthogonal-grid face-coordinate construction.

## v0.12.3 - 2026-04-06

- Surface-grid support for orthogonal grids.
- Updated 2D axisymmetric orthogonal-grid support for both rotational axes.
- Cleaned up unified-grid API internals after the public API audit.
- Ran source formatting across updated grid, I/O, multiblock, remapping, and test paths.
- Corrected HDF5 reconstruction paths for legacy and unified grids.
- Expanded multiblock validation support for orthogonal and spherical interface geometry.

## v0.12.2 - 2026-03-12

- Add public `basis_transfer_matrix`, `face_coordinate`, `FaceFluxGeometry`, and `face_flux_geometry`; expose native orthogonal centroids and views.
- Use the public basis transfer in multiblock exchange. Define face-flux metric vectors as outward active conserved rows in the physical basis.
- Improve spherical 3D centroid/volume stability and document geometric versus flux normals.

## v0.12.1 - 2026-03-04

- Makie extension coverage for legacy 1D, unified 2D, orthogonal 3D, and multiblock wireframe/mesh plotting paths.
- Fixed Makie extension coordinate-system dispatch for unified and orthogonal grids.
- Added an in-source dispatch migration guide for legacy orthogonal grid types.

## v0.12.0 - 2026-03-03

- Add unified `MappedGrid`, `DiscreteGrid`, and `OrthogonalGrid` APIs with coordinate/basis traits and continuous coordinate, Jacobian, metric, and volume queries.
- Add `computational_coordinate`/`InverseCoordinateResult`, metric cache modes (`:eager`, `:lazy`, `:off`), and explicit invalidation/refresh. Allow `compute_metrics=false, cache_mode=:off`.
- Add `MultiBlockMesh`, `BlockFace`, `BlockInterface`, validation/cache helpers, oriented interface exchange, and interblock coordinate transfer.
- Add Cartesian 2D/3D orthogonal constructors and public cell Jacobian, face metric, and face-area queries.
- Derive discrete Jacobians from interpolation gradients and make volumes coordinate/basis-aware. Preserve native centroids and supplied halo coordinates.
- Support unified HDF5 reads with cache/metric controls; fix multiblock exports and serialization.
- Replace legacy Cartesian/cylindrical/spherical/axisymmetric concrete type aliases with constructor functions returning `OrthogonalGrid`. Retain the identity `OrthogonalGrid(grid)` constructor.
- Move multiblock operations to `MultiBlockMeshes` and update unified-grid documentation.

## v0.11.2 and earlier

- Releases through `v0.11.2` are available via git tags.
