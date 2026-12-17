# Version History

## Unreleased

## [2.0.0-beta.13] - 2026-12-16

- Join mapped Lobatto grids with `IMCompositeVerticalGrid`. Retain both one-sided derivatives and quadrature weights at each shared depth, integrate continuously across elements and optionally smooth the bandwidth over the full column.
- Build a continuous vertical space directly with `IMGalerkinSpace.piecewiseChebyshev`. Detect sign changes of `N2-f0^2` or supply a grid. The constant test preserves the column flux budget, and polynomial degree and quadrature resolution can vary independently.
- Solve wave, PV and zero-APV problems on composite Galerkin grids. Evaluate modes between nodes and select either side of an interface for shear and geostrophic displacement. At jumps, the weak equations use each element's physical stratification.
- Run `directGalerkinModes` to reuse one stratification-based space at several wavenumbers. The convergence study checks fields, shear, primitives, fluxes, PV inversion and branch energies against independent references.
- Fix interpolation at a single Lobatto node, including an element endpoint.

## [2.0.0-beta.12] - 2026-12-16

- Reuse one mapped Chebyshev–Lobatto grid for spectral solves, differentiation, quadrature and bottom-referenced integration. Choose smoothed or unsmoothed bandwidth with `IMVerticalGrid.bandwidth`.
- Build a depth-orthonormal basis from supplied profiles with `IMGalerkinSpace`. Project vertical flux divergences with explicit boundary fluxes and solve free-surface wave, PV and boundary-buoyancy problems in the same space.
- Generate profiles ranked by kinetic energy after a surface impulse with `IMSurfaceImpulseModes`. The shared-grid example and convergence tests distinguish weak residuals from errors in profiles and surface shear.

## [2.0.0-beta.11] - 2026-11-05

- Provide explicit mapped Chebyshev–Lobatto calculus for physical-depth, WKB, and smoothed-bandwidth grids. The retained metric defines nodal derivatives, interpolation, quadrature, surface-referenced integrals, endpoint traces, and numeric snapshots independently of an EVP solve.

## [2.0.0-beta.10] - 2026-11-05

- Solve spectral APV modes in the finite subspace of the paired pencil when the reduced mass matrix is full rank. This excludes numerical representations of infinite roots from the signed APV mode inventory.

## [2.0.0-beta.9] - 2026-11-05

- Let `IMBackground` derive density and stratification from one supplied profile using spectral calculus, with `rho0` as the density at the upper boundary.

## [2.0.0-beta.8] - 2026-11-05

- Require SplineCore `^2.2.0`, the first released version providing the spline factories used by InternalModes.
- Integrate represented scalar and F/G products for physical reference forms and finite-difference RMS. Retain full scalar Gram matrices and contribution-wise positive majorants across projection and transform entry points, including selected columns and partial-depth integrals.
- Restore the physical coordinate scale in V2 native spectral integration over a partial depth interval.
- Resolve squared spectral profiles when computing scalar `rms` normalization. Enforce the same physical-projection capabilities for individual bases and collection pages while preserving auxiliary EVP pairings for assessment.
- Modernize V2 normalization with dimensionless `rmsF`, `rmsG`, generic `rms`, `maxAbsF`, `maxAbsG`, `surfaceF`, `waveEnergy`, `generalizedPotentialEnstrophy`, `meanDensityAnomalyEnergy` and `endpointResponse`. Reserve canonical names, remove legacy aliases and enum inputs, and retain replaceable custom rules. Remove `generalizedEnergy` normalization while preserving physical energy matrices and orthogonalization.
- Derive fixed-grid hydrostatic metrics from the actual normalized basis. Physical projection defaults to no recovery; use `projectPhysical`/`physicalDualMatrix` or explicit `recovery.transformForward`/`recovery.forwardMatrix`. Remove ambiguous `IMProjection.project` and `IMProjection.forwardMatrix` aliases.
- Require an explicit physical surface choice and `nModesPerInterval` for specialized interval families. Bulk `nModes` applies to every requested wavenumber, including zero; a full input-aligned vector permits unequal counts at repeated wavenumbers, sharing one maximal solve with selected-prefix provenance.

- Integrate shared observation recovery and native scalar physical adapters with the capable-basis API. Expose structured capabilities, scientific identity and construction evidence on each family; retain lazy normalization, signed forms, original integration effort and selected-coordinate physical duals.
- Use the manuscript boundary-buoyancy operation `orthogonalizeGeneralizedEnergy`, signed `boundaryDepth` and `boundaryResponseMatrix`. Preserve explicit endpoint inventories and negative/null directions, and remove general public rotations and the prescribed-sampling abstraction.

- Preserve sample-by-zero shapes when finite-difference bases evaluate empty mode inventories or their derivatives. Record unavailable exact requests in the bandwidth comparison explicitly, without retrying smaller inventories.

- Require explicit V2 `nModes` for numerical and analytical EVP solves and all bulk pages, including zero wavenumber. Unify scalar and collection `evaluate(z,variable=...,derivativeOrder=...)` syntax with explicit variables and zero-order default, retaining convenient profile/derivative methods. Add per-call normalization to ordinary and streamed collection evaluation, derive derivative support from actual basis capabilities, and reject unsupported requests before streaming callbacks. Preserve endpoint-coordinate meanings by rejecting incompatible normalization overrides. Correct the free-surface example's surface residual for the manuscript `F=D*Gz` convention, select the explicit `bandwidth` coordinate in its comparison example, and update affected examples and callers.

- Rename the V2 physical-column class from `IMModeBackground` to `IMBackground`, including constructors, type validation, error identifiers and callers. Physical defaults and numerical behavior are unchanged.

- Match neutral-label modes to the manuscript: fixed Dirichlet labels at both ends of every declared neutral interval, including physical boundaries, independent of generalized-energy coefficients. Return only positive sine modes and exact requested counts, including zero columns for zero count; remove the former Neumann/constant-label policy. Retain optional energy coefficients as provenance, preserve the continuous APV dual and its endpoint-source identity, and qualify earlier shared-grid recovery counts as evidence for the historical endpoint policy.

- Add `IMInternalModesDiscreteTransform.hydrostaticRoot` for the rigid-lid hydrostatic F/G mode-root transform (#55): one converged G family with the analytical F0/G0 sector, G_{Nz-1} root points, one nonnegative full-depth weight fit per candidate band, and strict or automatic retention by separate F and G energy errors. The default `truncatedCollocation` forward operator inverts the full root-grid span and keeps the retained rows, so modes inside the span do not leak into retained coefficients; `"galerkin"` is available. Returns the final `IMVerticalGrid`, an `IMHydrostaticRootTransformAssessment` and a reusable retained `IMHydrostaticModesBasis` (also `transform.basis`). The rigid-lid `hydrostaticFModes` family uses one G solve with analytical barotropic extension and `rmsF` normalization; its fixed-grid F/G transform and collection projections share continuous metrics. Rank and positivity decisions use energy-normalized coordinates, default root qualification refines recoverable root-count failures with physical-z fallback, and barotropic-only retention is supported. `IMInternalModesDiscreteTransform` accepts a named supplied forward operator per channel (`forwardOperator` accessor), and `IMProjection` solves nonnegative diagonal metrics by weighted QR instead of the normal equations.
- Add `IMVerticalGrid`, the shared physical sampling grid (points and weights) for all mode families and wavenumbers, independent of EVP solver coordinates. `smoothedBandwidth` is the provisional default: mapped Clenshaw-Curtis points in the Neumann-smoothed squared-frequency bandwidth, with smoothing length `2.5*D/(Nz-1)` from the coordinate-grid joint-recovery study. `physicalDepth`, `modeRoots` (classical root points with fitted nonnegative weights) and explicit grids share the same contract. Tests reproduce the study's archived neutral-layer nodes and weights.
- Reject supplied EVPs whose stratification does not match the constant or exponential analytical solution before constructing wave or APV modes. Check endpoints and interior depths with a pointwise relative tolerance, use `StratificationMismatch` consistently across both paths and `InvalidStratification` for malformed profiles, and retain EVP-owned gravity and rotation.
- Consolidate V2 creation around shared background → family problem → solver → capable family basis. Remove `IMModes` and the `IMModeBasis` wrapper; retain native diagnostics, signed pairings, derivatives, projections, custom normalization and transforms on the scientific family objects. `nModes` counts all retained columns, including special sectors; explicit `branch` requests use matching count vectors, zero requests are empty, and unavailable inventories raise `IMSolver:InsufficientModes` consistently. Add direct analytical solver and bulk construction, explicit canonical zero-APV endpoints (including empty inventories), and a specialized exact zero-depth wave basis. Apply the manuscript `F=D*Gz` wave convention to every public wave path, preserve the distinct hydrostatic and balanced conventions, and document dimensional coefficient migration. Descriptive normalization is lazy and reusable, with per-evaluation overrides and no repeat solve. Preserve current rotation inputs and separate classical N-based `"wkb"` and rotation-aware `"bandwidth"` coordinates.
- Add independent analytical V2 neutral-label modes on explicit neutral intervals, with depth normalization, fixed interval-endpoint labels, and continuous-normalization APV projection. Preserve interval/local-mode identities in basis collections and test analytical profiles, derivatives, orthogonality and complex APV recovery independently of sampled Gram fitting.
- Solve V2 generalized-energy/APV and generalized-potential-enstrophy modes as regular paired F/G problems for nonnegative stratification, including neutral intervals. Preserve public eigenvalue units and F projection; retain solved inverse depths for stable equivalent depths and use a positive Rayleigh quotient for enstrophy eigenvalues.
- Extend numerical zero-APV endpoint responses, mean-density-anomaly modes, and composed geostrophic transforms to neutral stratification. Reduce fully neutral finite families explicitly and retain signed modes and physical null-space exclusions without introducing a stratification floor.
- Use conservative staggered F/G finite differences for the paired geostrophic problems and zero-APV responses, avoiding alternating-grid eigenmodes while preserving the discrete Rayleigh identity.
- Add independent regular-equation references and a neutral-layer readiness report for the observable balanced families. The separate analytical basis supplies neutral-label states; the coordinate-grid comparison rerun remains outside this change.
- Replace V2 public `f0` inputs with `rotationRate` and `latitude`, matching the WaveVortexModel base defaults of Earth rotation and 33 degrees north. Retain derived read-only `f0` in physical coefficient contexts; use `rotationRate=0` for the former nonrotating default.
- Provide separate classical N-based `wkb` and rotation-aware squared-frequency `bandwidth` solver coordinates. Keep one consistent Chebfun map and calculus for each coordinate, and support neutral layers with the bandwidth monitor when it remains positive without changing the physical EVP.
- Add a bounded legacy-versus-bandwidth coordinate study reporting independently qualified consecutive resolved-mode counts before broader adoption.

## [2.0.0-beta.7] - 2026-09-14

- Add `assessQuadraticDealiasing` for inexpensive `none`, `fixedFraction`, and `effectiveBandwidth` policies on common-coordinate F/G samples or Chebyshev coefficients. Return per-mode spectral evidence and masks while leaving model-specific prefix selection to callers.
- Use independently scaled channel energy and bounded FFT batches without new dependencies, eigenproblems, or pairwise product surveys. Preserve nonzero coefficient tails at full energy coverage and report small tail energies without cancellation.
- Document the heuristic's coordinate, sampling, and complexity contract; add focused polynomial, scale-invariance, empty-inventory, batching, and tiny-tail regressions.

## [2.0.0-beta.6] - 2026-09-14

- Skip unused sampled differentiation during built-in spectral G-mode sign orientation when every surface value already determines the sign. Retain the original full-width derivative calculation for derivative-dependent modes and preserve custom basis, custom solver and F-form dispatch.
- Preserve orientation tolerances and decisions, including floating-point behavior at derivative cutoffs. Add independent legacy-oracle regressions across stratifications, coordinates, boundary conditions and override paths.

## [2.0.0-beta.5] - 2026-09-14

- Speed up bulk wave-mode construction and convergence assessment by sharing evaluation operators and normalization, batching mode comparisons, and reusing endpoint recipes, spectral differentiation, and zero-mode assessments.
- Preserve public APIs, scientific tolerances, mode selection, physical normalization, and complete diagnostics. Add regression coverage for shared preparation and bulk evaluation.
- Classify MDA null norms relative to each mode's positive generalized-energy majorant, removing dependence on arbitrary eigenvector amplitudes and unrelated candidate columns. Preserve signed normalization and reject genuinely null modes; automatic selection can now reach its measured physical-grid Gram cutoff for sharp mixed-layer profiles.

## [2.0.0-beta.4] - 2026-09-09

- Add `assessModeConvergence` for per-mode comparisons of explicitly prepared eigenproblem refinements, with scientific-label matching, common sign alignment, relative equivalent-depth/shape/derivative and joint H¹ measurements, and caller-owned tolerances. No additional solves or automatic mode selection occur during assessment.
- Allow exact bulk wave construction to request different positive mode counts at each horizontal wavenumber while preserving scalar shorthand, repeated-wavenumber consistency and independent inertial counts. Add a reproducible example plotting mode-convergence and physical-grid limits versus wavenumber.

## [2.0.0-beta.3] - 2026-09-08

- Scale Chebyshev coefficient unknowns in the V2 spectral eigensolve to reduce derivative-amplified roundoff in long external waves. Recover the original native coefficients before finite-mode filtering and normalization; retain the physical EVP, boundary conditions, requested modes and finite-difference behavior. Add direct and sampled vertical-momentum regressions across coordinate choices and spectral resolutions.

## [2.0.0-beta.2] - 2026-09-08

- Added `IMBasisCollection` and `IMProjection` with hidden basis-owned pairing descriptors, structured assessment results, and separate explicit checking functions. Scientific labels, unequal page counts, supplied samples/weights, signed physical duals, positive error norms, and unsupported capabilities remain explicit.
- Added exact bulk wave construction with shared preparation, ordered/repeated wavenumber mapping, independent zero-wavenumber inertial counts, and bounded continuous evaluation. The shared scalar/bulk solve preserves equation equilibration and consistent finite-mode filtering.
- Added `IMProductAssessmentPlan`, factor/output structures, budget reservation before evaluation, independent-reference diagnostics, coverage comparison, and advisory decisions that preserve scientific counts and endpoints.
- Preserved direct-projection and prefix provenance. The three new public classes replace the unreleased recipe, inventory, and assessment-result classes; released transform APIs remain available.

## V2 development through 2.0.0-beta.1
- stabilized the analytical negative-APV characteristic determinant for strongly localized endpoint modes by cancelling known Bessel exponential factors before root finding; added independent spectral and endpoint-residual checks
- equilibrated generalized eigenproblem rows before solving, reducing high-resolution APV mode and endpoint-response errors while preserving the physical matrices for mode classification and diagnostics
- made spectral stretched-coordinate maps, inverse maps, Jacobians, and second derivatives use one smooth Chebfun representation, removing the inconsistent trapezoidal/PCHIP and endpoint-gradient error floor in WKB and density coordinates
- corrected solved G-mode normalization and projection to use the canonical EVP interior weight, including `(N2-f0^2)/g` for fixed-wavenumber waves and `(N2-omega^2)/g` for fixed-frequency waves; positive majorants now also take the absolute interior weight
- removed the obsolete legacy fixed-frequency normalization path from production solvers, analytical helpers, examples, tests, and user documentation
- added the induced Hilbert-majorant APIs `majorantInnerProduct`, `majorantGramMatrix`, `majorantNorm`, and `targetMajorantGramMatrix`; retained signed Pontryagin projection and spectra; and enabled coupled APV quadratic certification with retained negative modes by measuring relative errors in the positive majorant
- moved singular-pencil rejection into generic eigenpair processing and made zero-norm classification mode-local, preventing near-null generalized eigenvectors and unrelated large columns from corrupting physical mode selection
- identified the integrated V2 development package as `2.0.0-beta.1`; this remains a prerelease and does not declare or publish a stable V2 API
- reconciled the scalar and aligned transform contracts, centralized retained-band fitting and normalization policy, simplified redundant validation, and qualified the V2 API, examples, generated reference, and installed package as one integration increment
- replaced the V2 analytical SQG-profile and availability-report APIs with concrete constant- and exponential-stratification `geostrophicZeroAPVModesAtWavenumber` constructors, exact canonical `F/G` endpoint responses, and an `IMAnalyticalGeostrophicZeroAPVModesBasis` supporting the numerical quadratic-form and rotation contracts
- replaced the projected surface-geostrophic API with coefficient-independent `IMGeostrophicZeroAPVModes` boundary-response problems, page-shaped canonical `F/G` bases, explicit physical-energy and endpoint-buoyancy forms, and boundary-depth, surface-buoyancy, and custom symmetric-pencil rotations
- added the public v2 `IMInternalModes.geostrophicAPVModes` generalized-energy APV factory, signed endpoint-limit mappings and metadata, exact numerical zero retention, volume-only `depth` normalization, and exact constant-stratification trigonometric/affine/hyperbolic branches with independent factory, endpoint, normalization, analytical-root, and refined-spectral regression coverage
- added exact exponential-stratification generalized-energy geostrophic APV modes, including positive, zero, and negative equivalent-depth branches, free-surface and rigid-lid conventions, all finite/zero/infinite endpoint limits, signed-spectrum diagnostics, and analytical-versus-numerical regression coverage
- added v2 scalar discrete Galerkin transforms on caller-supplied points and quadrature weights, including forward and inverse matrices, forward and back transform methods, sampled metrics, continuous Gram targets, and transform-quality diagnostics
- added fixed-point v2 quadrature fitting with normalized Gram objectives, nonnegative full-depth constraints, custom least-squares systems, and fitted-versus-geometric diagnostics
- made fixed-point fitting depth-scale robust and added v2 walkthroughs for default and custom scalar discrete-transform workflows
- added v2 `pointsFromModeRoots` grids with automatic auxiliary-mode solves and native Chebyshev root finding for all spectral coordinate choices
- compressed the normalized Gram Frobenius fit to independent symmetric mode pairs
- added exact point-limited scalar transform construction and `IMDiscreteTransformAssessment`, including one-rule retained-prefix Gram diagnostics, optional rejected-mode leakage and scalar quadratic-aliasing policies, strict explicit-band failures, and constant/exponential/DCT-I regression coverage
- added aligned internal-mode `F/G` discrete transforms with one shared point-and-weight rule, variable-qualified synthesis and projection matrices, zero-column active projectors, endpoint and physical metadata snapshots, stacked shared-weight fitting, worst-channel Gram and leakage policies, and coupled `FF->F`, `FG->G`, and `GG->F` quadratic-aliasing assessment
- added `IMGeostrophicTransform` to compose generalized-energy APV transforms with boundary-normalized or rotated geostrophic zero-APV coordinates, including admissible-state inversion, generic volume-plus-endpoint source projection, explicit wavenumber pages, singularity diagnostics, and arbitrary trailing field dimensions
- added generalized-energy mean-density-anomaly `G` modes with finite/zero/inactive endpoint limits, signed-unit normalization and signatures, exact constant-null handling, surface-referenced spectral `F` integration, aligned sampled transforms with direct `G` projection and diagnostic `F` synthesis, and rejection of numerically finite representations of infinite generalized eigenmodes

### Earlier V2 development

- added the parallel v2 `IMEigenvalueProblem` architecture with physical-coordinate EVP descriptors, structured operators, first-class boundary conditions, coordinate-aware spectral/WKB/density/finite-difference solvers, and `IMBasisSet`
- moved v2 modal normalization ownership to `IMBasisSet` so solved native modes can be reinterpreted with different normalizations without re-solving the EVP
- added v2 analytical solution families for constant and exponential stratification
- renamed v2 wave EVPs to `waveModesAtWavenumber` and `waveModesAtFrequency`, with `hydrostaticGModes` now using the fixed-frequency wave EVP at `omega=0`
- added native-coordinate v2 inner products for spectral, WKB spectral, and density spectral solvers, including endpoint surface and bottom weights outside the interior integral
- added separate `UnitTestsV2` regression coverage and `ExamplesV2` scripts for the new IM stack
- added index policies for active-boundary mode counts, including the manuscript positive-boundary and negative-boundary PE conventions
- added v2 regression tests for coordinate pullbacks, index policies, finite-difference grid ownership, basis-owned normalization, partial-depth Gram matrices, and unsupported analytical-basis operations
- expanded the partial-depth observational projection example with configurable sampling scenarios, Gaussian ensemble coefficient realizations, physical G-mode potential-energy spectra, observed-space completeness diagnostics, and spectral-window plots
- added a hydrostatic quadrature accuracy comparison example that separates mode-shape, root, solver, retained-band, and positive-weight effects in Parseval diagnostics
- added geostrophic normalization support and diagnostics for the analytical constant and exponential stratification solvers, with smoke-test coverage
- updated the physical sampling quadrature optimization example to use geostrophic normalization

## [1.4.0] - 2026-05-08
- added component-role-aware `InternalModesBasis`, `InternalModesTransform`, and `InternalModesProjection` classes for vertical transforms, fixed-grid projections, observational projections, vertical spectra, and annotated persistence
- added vertical-transform examples for wave-vortex-model integration sketches and component-role-aware modal spectra
- added a direct `ClassAnnotations ^1.2.1` dependency for NetCDF-backed annotated persistence through `CAAnnotatedClass`

## [1.3.0] - 2026-05-06
- ported the spectral speedup refactor into the `@InternalModesSpectral` class-folder layout
- added `modesAtQuadraturePoints` for computing resolved modes on mode-adapted quadrature points
- refreshed spectral internal state when `nEVP` changes, including WKB stretched-grid derivative state
- fixed `BSpline` initialization in `InternalModesBase`
- added speedup exploration helpers under `Extras/SpeedupExploration`
- expanded automated smoke coverage for quadrature points, `nEVP` refresh behavior, legacy quadrature wrappers, and spline initialization

## [1.2.0] - 2026-04-20
- modernized the non-spectral constructors to explicit name-value initialization while preserving the `InternalModesSpectral` and `InternalModesWKBSpectral` constructor contracts
- updated the `InternalModes` wrapper to forward constructor options through the new named-argument paths without breaking wrapper-level properties such as diagnostics and boundary-condition settings
- renamed the former script-only `UnitTests` collection to `Examples`, repaired the example scripts and local asset loading, and added a real `matlab.unittest` smoke suite under `UnitTests`
- refreshed direct constructor call sites and documentation snippets to match the new constructor forms and current spline dependency APIs
- modernized the core user-facing mode API to lowerCamel method names such as `modesAtFrequency`, `modesAtWavenumber`, `surfaceModesAtWavenumber`, and `showLowestModesAtFrequency`, while preserving the legacy UpperCamel names as hidden compatibility aliases and updating the docs, examples, and smoke tests accordingly
- modernized the direct eigenmatrix helper API to lowerCamel `eigenmatricesForFrequency` and `eigenmatricesForWavenumber`, while preserving the legacy UpperCamel names as hidden compatibility aliases and updating the developer-facing docs and smoke tests accordingly

## [1.1.0] - 2026-04-09
- updated spline-based interpolant construction to the `Distributions` 2.0 named-argument API
- raised the `SplineCore` dependency floor to `^2.0` and added a direct `Distributions ^2.0` dependency for the package's direct `NormalDistribution` usage

## [1.0.1] - 2025-12-09
- Initial CI release
