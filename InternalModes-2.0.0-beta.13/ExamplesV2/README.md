# V2 examples

These developer-facing scripts exercise the prerelease V2 API. They are not registered as website tutorials.

Start with the scripts that demonstrate normal application workflows:

- `HydrostaticModesExponentialStratification.m` — solve and normalize an aligned hydrostatic family.
- [directGalerkinModes.m](directGalerkinModes.m) — build a vertical space from stratification and reuse it for PV, waves and a unit surface response.
- [galerkinModesOnSharedGrid.m](galerkinModesOnSharedGrid.m) — supply a constant, selected spectral modes and surface impulse profiles on one grid.
- `WaveVortexVerticalGridDesign.m` — choose a point-limited F/G grid and retained mode count, retain negative APV modes, and compare signed projection diagnostics with positive Hilbert-majorant error magnitudes.
- `GeostrophicGeneralizedPotentialEnstrophyModes.m` — compare generalized-potential-enstrophy modes, independently designed mode-root grids, and fitted quadrature weights at several horizontal wavenumbers.
- `GeostrophicModesExponentialStratification.m` — construct generalized-energy APV modes through the public factory.
- `GeostrophicTransformComposition.m` — compose APV and zero-APV coordinates.
- `MeanDensityAnomalyModes.m` — project displacement and synthesize mean pressure.
- `AnalyticalGeostrophicZeroAPVModes.m` — use exact constant/exponential boundary modes.
- `waveModeCountsByWavenumber.m` — plot converged, grid-supported and combined leading wave-mode counts at every distinct positive Fourier radius of a specified periodic domain. Uses a fixed physical WKB–Chebyshev grid, two explicit eigenproblem resolutions, and the physical G Gram metric; reports the zero-wavenumber inertial inventory separately.

## Build a common space for dynamics

With InternalModes v2 and its dependencies installed, run the example directly. From a source checkout with the dependencies on the path, first run `addpath(pwd,"ExamplesV2","UnitTestsV2")` in the repository root.

```matlab
r = directGalerkinModes();
r.space.grid.interfaces
r.space.diagnostics.degree
r.space.diagnostics.quadraturePoints
r.space.nModes
r.diagnostics
r.solutions(2).waves.modeInfo
suite = matlab.unittest.TestSuite.fromClass(?IMDirectGalerkinWorkflowTests);
assertSuccess(run(suite))
```

The example detects the crossing at −250 m and constructs 157 directions on two elements. It solves for PV once. Each entry in `r.solutions` holds the waves, unit surface response and reconstructed fields at one wavenumber. The two columns of `phi` and `G` prescribe surface anomalies of zero and one. Compare them with `r.exact`. Run `results = IMDirectGalerkinWorkflowTests.measureConvergence();` for the full [degree, quadrature and map comparisons](../Documentation/GalerkinVerification.md).

## Supply profiles on a single grid

```matlab
r = galerkinModesOnSharedGrid();
r.diagnostics
grid = IMVerticalGrid.wkb(r.background,513);
s = galerkinModesOnSharedGrid(grid=grid,seedCounts=[1 8 3],nImpulse=4);
suite = matlab.unittest.TestSuite.fromClass(?IMGalerkinWorkflowTests);
assertSuccess(run(suite))
```

The default uses 513 smoothed-bandwidth points in a 1,000 m column at 33° N. The upper 250 m have buoyancy frequency below the inertial frequency. A constant, eight free waves (one surface, five internal and two subinertial) and six surface impulse profiles span 15 directions. The reduced solver determines its own branch counts. Check `r.diagnostics.surfaceShearError` before assuming the grid resolves every impulse profile.

Compare `r.inversions(j).phi` and `r.inversions(j).G` with `r.exact.phi` and `r.exact.G`. The three solutions use different PV surface weights. The columns prescribe surface buoyancy anomalies of zero and one. `phiSpread` measures relative agreement between surface weights, while `displacementError` measures the absolute depth RMS error against the exact interior displacement.

Run `[byGrid,bySpace] = IMGalerkinWorkflowTests.measureConvergence();` to reproduce the grid and trial-space comparisons. The source checkout includes the results in `Documentation/GalerkinVerification.md`.

## Wave counts

Run the wave-count example after adding InternalModes and its dependencies to the MATLAB path:

```matlab
addpath ExamplesV2
result = waveModeCountsByWavenumber();
% Or select a new output directory and a finer physical sampling grid:
result = waveModeCountsByWavenumber(Nz=33,outputDirectory="wave-counts-33");
```

The default is a 1 km square periodic domain with 16 × 16 horizontal points, 1 km depth, 25 vertical points, and exponential stratification with surface N = 0.01 s⁻¹ and scale depth 400 m. It requests 24 wave modes (including the external mode) and independently requests 12 inertial modes. Eigenproblem resolutions are 96 and 144; the comparison uses relative equivalent-depth and joint H¹ errors at tolerance 10⁻⁵, and the sampled Gram tolerance is 1%. These are explicit example policies, not universal physical accuracy guarantees. Reaching the candidate ceiling gives a lower bound on usable modes; it does not establish the true maximum. Increasing horizontal resolution extends the examined wavenumber range, whereas changing vertical points changes the fixed physical sampling rule.

Each run writes PNG/PDF figures, wave and inertial count tables, per-mode convergence measurements, per-prefix Gram measurements, the physical quadrature rule and JSON provenance. With no `outputDirectory`, it creates a unique temporary directory and prints its location. Existing output directories are rejected. The source revision and dirty-worktree state are recorded when run from an authoring checkout. Mode convergence and sampled-transform evidence remain separate; neither the plot nor its combined count certifies quadratic products, leakage from arbitrary excluded modes, or absolute solver accuracy. The two-resolution comparison can be repeated at higher resolutions to strengthen the evidence.

See [Resolved-mode convergence and counts by wavenumber](../Documentation/ModeConvergenceAssessment.md) for the measurement definitions, exact count-map contract and interpretation.

The `DiscreteTransform*` scripts isolate individual transform concepts. `DiscreteTransformCustomObjective.m` and `QuadratureWeightRegularizationSweep.m` are investigations of alternative fitting objectives, not recommended production settings.
