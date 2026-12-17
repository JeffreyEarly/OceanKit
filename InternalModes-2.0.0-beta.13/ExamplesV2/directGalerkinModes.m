function result = directGalerkinModes(options)
% Solve waves, PV and boundary buoyancy from a stratification profile.
%
%   r = directGalerkinModes();
%   r.space.grid.interfaces
%   r.space.diagnostics
%   r.diagnostics
%   r.solutions(2).waves.modeInfo
%   fine = IMGalerkinSpace.piecewiseChebyshev(r.space.grid,degree=[176 24]);
%   s = directGalerkinModes(space=fine,kappa=1e-4);
%
% - Parameter options.space: optional replacement space for the same 1000 m column
% - Parameter options.kappa: positive horizontal wavenumbers in radians per meter
% - Returns result: common space and PV modes, per-wavenumber solutions and checks
arguments (Input)
    options.space (1,1) IMGalerkinSpace
    options.kappa (1,:) double {mustBeNonempty,mustBeReal,mustBeFinite,mustBePositive} = [1e-5 1e-4 1e-3]
end
arguments (Output)
    result (1,1) struct
end

% The upper 250 m have N < |f|. Let the factory find the crossing.
D = 1000;
rotationRate = 7.2921e-5;
latitude = 33;
f = 2*rotationRate*sind(latitude);
N2 = @(z) f^2*(1/4+12*(z/D).^2);
background = IMBackground(N2=N2,zDomain=[-D 0],latitude=latitude,rotationRate=rotationRate,surfaceCondition="freeSurface");
if isfield(options,"space")
    space = options.space;
else
    space = IMGalerkinSpace.piecewiseChebyshev(background);
end
g = background.g;
pvEVP = IMInternalModes.geostrophicAPVModes(background,g0=-g,gd=Inf);
pv = space.solveEVP(pvEVP);

% The constant test measures the difference between the two imposed fluxes.
z = space.grid.z;
L = 10; % meters
J = exp(z/L);
flux = space.projectFluxDivergence(J,surfaceFlux=1,bottomFlux=exp(-D/L));
balanceError = abs(D*flux(1)-(1-exp(-D/L)));

% Prescribe G = x^2 and two surface anomalies. Integrating phi_z = -N^2 G/g
% from the surface gives the exact streamfunction in each column.
x = 1+z/D;
Bs = [0 1];
integralN2G = D*f^2*(49/12*(1-x.^3)-6*(1-x.^4)+12/5*(1-x.^5));
phi = 1-Bs+integralN2G/g;
G = x.^2;
rmsDepth = @(v) vecnorm(sqrt(space.grid.weights/D).*v);
runs = cell(size(options.kappa));
reports = cell(size(options.kappa));
for j = 1:numel(options.kappa)
    kappa = options.kappa(j);
    waveEVP = IMInternalModes.waveModesAtWavenumber(background,k=kappa);
    waves = space.solveEVP(waveEVP);
    problem = IMGeostrophicZeroAPVModes.atWavenumber(background,kappa,endpoints="surface");
    bb = space.solveGeostrophicZeroAPVModes(problem);

    % Reuse the PV eigensystem. The unit response supplies the missing
    % surface anomaly after projecting the prescribed interior PV.
    q = -kappa^2*phi-(f^2/g)*(2*x/D);
    mu = pv.inversionFactors(kappa);
    A = -(pv.coefficients'*space.project(q))./mu.';
    Abb = Bs-pv.boundaryTraces.B(2,:)*A;
    recoveredPhi = pv.F(z)*A+bb.F(z)*Abb;
    recoveredG = pv.GInterior(z)*A+bb.GInterior(z)*Abb;
    runs{j} = struct(kappa=kappa,waves=waves,bb=bb,mu=mu,q=q,A=A,Abb=Abb,phi=recoveredPhi,G=recoveredG);

    branch = waves.modeInfo.branch;
    reports{j} = struct(kappa=kappa,surface=nnz(branch=="surface"),internal=nnz(branch=="internal"), ...
        subinertial=nnz(branch=="subinertial"),uncertainSigns=nnz(~waves.diagnostics.depthSignResolved), ...
        waveResidual=max(waves.diagnostics.weakResidual),phiError=max(rmsDepth(recoveredPhi-phi)./rmsDepth(phi)), ...
        displacementError=max(rmsDepth(recoveredG-G)));
end

result = struct(background=background,space=space,pv=pv,solutions=[runs{:}],diagnostics=struct2table(vertcat(reports{:})), ...
    exact=struct(phi=phi,G=G,Bs=Bs),scaleHeight=L,fluxCoefficients=flux,fluxBalanceError=balanceError);
if nargout == 0
    disp(space.diagnostics)
    disp(result.diagnostics)
    fprintf("Column flux balance error %g\n",balanceError)
end
end
