function result = galerkinModesOnSharedGrid(options)
% Solve for waves, PV and boundary buoyancy on one mapped Lobatto grid.
%
%   r = galerkinModesOnSharedGrid();
%   r.diagnostics
%   grid = IMVerticalGrid.wkb(r.background,513);
%   s = galerkinModesOnSharedGrid(grid=grid,seedCounts=[1 8 3],nImpulse=4);
%
% The default uses 513 smoothed-bandwidth points. Supply a compatible
% IMVerticalGrid on [-1000,0] m to change the sampling and calculus.
% seedCounts gives surface, internal and subinertial wave counts.
% nImpulse counts decaying profiles, with the constant included separately.
% The two columns of each inversion correspond to surface anomalies 0 and 1.
arguments (Input)
    options.grid (1,1) IMVerticalGrid
    options.seedCounts (1,3) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative} = [1 5 2]
    options.nImpulse (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative} = 6
end
arguments (Output)
    result (1,1) struct
end

% N crosses |f| at 250 m depth. The upper quarter supports trapped waves.
D = 1000;
latitude = 33;
rotationRate = 7.2921e-5;
f = 2*rotationRate*sind(latitude);
N2 = @(z) f^2*(1/4+12*(z/D).^2);
background = IMBackground(N2=N2,zDomain=[-D 0],latitude=latitude,rotationRate=rotationRate,surfaceCondition="freeSurface");
g = background.g;
kappa = 1e-4; % radians per meter
if isfield(options,"grid")
    grid = options.grid;
else
    grid = IMVerticalGrid.bandwidth(background,513);
end
z = grid.z;

% Both eigensolvers use the same span. Only the seed solve requests counts.
solver = IMSolverSpectral(grid=grid);
waveEVP = IMInternalModes.waveModesAtWavenumber(background,k=kappa);
seeds = solver.solveEVP(waveEVP,branch=["surface" "internal" "subinertial"],nModes=options.seedCounts);
impulse = IMSurfaceImpulseModes(grid,nModes=options.nImpulse);
profiles = [impulse.constant seeds.F(z) impulse.F(z)];
space = IMGalerkinSpace(grid,profiles);
waves = space.solveEVP(waveEVP);
problem = IMGeostrophicZeroAPVModes.atWavenumber(background,kappa,endpoints="surface");
bb = space.solveGeostrophicZeroAPVModes(problem);

% For J=1+x^2, the constant test gives (J_s-J_b)/D = 1/D.
x = (z+D)/D;
J = 1+x.^2;
fluxCoefficients = space.projectFluxDivergence(J,surfaceFlux=2,bottomFlux=1);

% Manufacture G=x^2 and integrate phi_z=-N^2*G/g from phi(0)=1-Bs.
% In terms of t=1-x the integral is a polynomial that vanishes at t=0.
t = -z/D;
integralN2G = D*f^2*((t-t.^2+t.^3/3)/4+4*t.^3-6*t.^4+12*t.^5/5);
Bs = [0 1];
phi = (1-Bs)+integralN2G/g;
q = -kappa^2*phi-(f^2/g)*(2*x/D);

% Change only the PV surface weight. The unit response is common to all
% three choices. Use the interior G for volume errors, even at grid nodes.
g0 = [Inf -g -g/2];
qProjected = space.project(q);
inversions = repmat(struct(g0=[],pv=[],A=[],Abb=[],phi=[],G=[]),size(g0));
for j = 1:numel(g0)
    pvEVP = IMInternalModes.geostrophicAPVModes(background,g0=g0(j),gd=Inf);
    pv = space.solveEVP(pvEVP);
    mu = pv.inversionFactors(kappa);
    A = -(pv.coefficients'*qProjected)./mu.';
    Abb = Bs-pv.boundaryTraces.B(2,:)*A;
    reconstructed = pv.F(z)*A+bb.F(z)*Abb;
    G = pv.GInterior(z)*A+bb.GInterior(z)*Abb;
    inversions(j) = struct(g0=g0(j),pv=pv,A=A,Abb=Abb,phi=reconstructed,G=G);
end

branches = waves.modeInfo.branch;
diagnostics = struct(nPoints=grid.nPoints,rank=space.diagnostics.rank, ...
    waveCounts=[nnz(branches=="surface") nnz(branches=="internal") nnz(branches=="subinertial")], ...
    impulseSampling=impulse.diagnostics.sampling.status,surfaceShearError=impulse.diagnostics.sampling.surfaceShearError, ...
    fluxBalanceError=abs(D*fluxCoefficients(1)-1), ...
    waveResidual=max(waves.diagnostics.weakResidual),boundaryResidual=bb.diagnostics.weakResidual);
diagnostics.pvResidual = arrayfun(@(s) max(s.pv.diagnostics.weakResidual),inversions);
rmsDepth = @(values) vecnorm(sqrt(grid.weights/D).*values);
diagnostics.displacementError = arrayfun(@(s) max(rmsDepth(s.G-x.^2)),inversions);
reference = inversions(1).phi;
diagnostics.phiSpread = arrayfun(@(s) max(rmsDepth(s.phi-reference)./rmsDepth(reference)),inversions);
exact = struct(q=q,phi=phi,G=x.^2,Bs=Bs);
result = struct(background=background,kappa=kappa,grid=grid,seeds=seeds,impulse=impulse,space=space, ...
    waves=waves,bb=bb,inversions=inversions,exact=exact,J=J,fluxCoefficients=fluxCoefficients,diagnostics=diagnostics);
if nargout == 0
    disp(diagnostics)
end
end
