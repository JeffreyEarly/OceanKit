function [series,info] = computeImpulseSpectrum(nModes)
% Solve in unit depth. Compare the two expansions on a common depth rule
% independent of both the diffusion quadrature and the user's sample grid.
tolerance = 1e-6;
if nModes == 0
    series = struct(eigenvalues=zeros(1,0),index=zeros(1,0),coefficients=zeros(0,0));
    info = struct(status="empty",tolerance=tolerance,expansionSizes=[0 0], ...
        relativeEigenvalueChange=zeros(1,0),subspaceError=0,meanError=0,gramError=0, ...
        surfaceConditionError=zeros(1,0),traceDeficit=NaN);
    return
end
base = compressedSpectrum(nModes,20,33);
[series,traceDeficit] = compressedSpectrum(nModes,24,45);
relativeChange = abs(base.eigenvalues./series.eigenvalues-1);

% Resolve the thin surface profiles in fractional depth x measured down
% from the surface. Compare spaces even if individual vectors change sign.
edges = [0 2.^(-45:0)];
[nodes,weights] = legpts(12,[0 1]);
x = reshape(nodes(:)*diff(edges)+edges(1:end-1),[],1);
w = reshape(weights(:)*diff(edges),[],1);
coarse = IMSurfaceImpulseModes.evaluateSeries(base,x,0);
fine = IMSurfaceImpulseModes.evaluateSeries(series,x,0);
[U,~] = qr(sqrt(w).*coarse,"econ");
[V,~] = qr(sqrt(w).*fine,"econ");
subspaceError = norm(V-U*(U'*V),2);
meanError = norm(w.'*fine,inf);
gramError = norm(fine'*(w.*fine)-eye(nModes),2);

% Check the one-sided boundary condition independently of the sampled
% derivative. The two kernel evaluations use different analytic formulas.
surface = IMSurfaceImpulseModes.evaluateSeries(series,0,0);
slope = IMSurfaceImpulseModes.evaluateSeries(series,0,1);
surfaceError = abs(series.eigenvalues.*slope./surface-1);
errors = [relativeChange subspaceError meanError gramError surfaceError];
if any(~isfinite(errors) | errors > tolerance)
    error("IMSurfaceImpulseModes:UnresolvedSpectrum", ...
        "The continuous expansion failed its %.3g accuracy check for %d profiles (largest error %.3g). Request fewer modes.", ...
        tolerance,nModes,max(errors));
end
info = struct(status="converged",tolerance=tolerance,expansionSizes=[numel(base.index) numel(series.index)], ...
    relativeEigenvalueChange=relativeChange,subspaceError=subspaceError,meanError=meanError, ...
    gramError=gramError,surfaceConditionError=surfaceError,traceDeficit=traceDeficit);
end

function [series,traceDeficit] = compressedSpectrum(nModes,order,cutoffPower)
% C_mn = 2/(pi^2*(m^2+n^2)) in the depth-RMS basis sqrt(2)*cos(n*pi*x).
% Keep 1:32 exactly. Each successive block N+1:2N has a Gaussian rule
% for the discrete sum over integers, with total weight N.
count = 32+order*(cutoffPower-5);
if nModes > count
    error("IMSurfaceImpulseModes:UnresolvedSpectrum","The diffusion expansion has fewer than %d directions. Request fewer modes.",nModes);
end
index = zeros(count,1);
weights = ones(count,1);
index(1:32) = 1:32;
j = (1:order-1).';
for power = 5:cutoffPower-1
    N = 2^power;
    % Jacobi matrix for orthogonal polynomials on N equally weighted integers.
    offDiagonal = (j/2).*sqrt((N^2-j.^2)./(4*j.^2-1));
    [vectors,offsets] = eig(diag(offDiagonal,1)+diag(offDiagonal,-1),"vector");
    rows = 32+(power-5)*order+(1:order);
    index(rows) = (3*N+1)/2+offsets;
    weights(rows) = N*vectors(1,:).^2;
end

rootWeight = sqrt(weights);
C = (rootWeight*rootWeight.')./(index.^2+index.'.^2);
[vectors,mu] = eig(C,"vector");
[mu,order] = sort(mu,"descend");
mu = mu(1:nModes).';
if mu(end) <= eps(mu(1))*count || any(diff(mu) >= 0)
    error("IMSurfaceImpulseModes:UnresolvedSpectrum","The requested impulse spectrum reaches numerical roundoff. Request fewer modes.");
end
% Restore the second square root of the quadrature weight for the summed
% reconstruction. Orient every profile to have positive surface velocity.
coefficients = rootWeight.*vectors(:,order(1:nModes));
coefficients = coefficients.*sign(sum(coefficients,1));
series = struct(eigenvalues=(2/pi^2)*mu,index=index.',coefficients=sqrt(2)*coefficients./mu);
traceDeficit = 1-(12/pi^2)*trace(C);
end
