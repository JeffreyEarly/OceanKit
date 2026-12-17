function reference = galerkinReferenceProfiles(bg,k,interfaces)
% Compare on independent physical-depth Gauss rules, split at any interfaces.
arguments
    bg (1,1) IMBackground
    k (1,1) double
    interfaces (1,:) double = zeros(1,0)
end
edges = [bg.zDomain(1) interfaces bg.zDomain(2)];
z = cell(numel(edges)-1,1);
w = cell(size(z));
for j = 1:numel(z)
    n = 161;
    if j == 1
        n = 321;
    end
    [nodes,weights] = legpts(n,edges(j:j+1));
    z{j} = nodes(:);
    w{j} = weights(:);
end
reference.z = vertcat(z{:});
reference.m = vertcat(w{:})/bg.D;
reference.kD = k*bg.D;
problem = IMInternalModes.waveModesAtWavenumber(bg,k=k);
for n = [641 769]
    solver = IMSolverSpectral(nEVP=n,coordinateKind="z");
    modes = solver.solveEVP(problem,branch=["surface" "internal" "subinertial"],nModes=[1 2 1]);
    if n == 641
        coarse = modes;
    end
end
reference.waves = modes;
[reference.hError,reference.shapeError] = galerkinWaveErrors(coarse,reference);

% The waveEnergy normalization makes squared amplitudes energy fractions.
info = modes.modeInfo;
a = zeros(size(info.branch));
a(info.branch == "internal" & info.branchIndex == 1) = sqrt(0.3);
a(info.branch == "subinertial" & info.branchIndex == 1) = sqrt(0.7);
F = modes.F(reference.z)*a;
G = modes.G(reference.z)*a;
energy = reference.m.'*(abs(F).^2+reference.kD^2*abs(G).^2);
reference.probe = [F G]/sqrt(energy);

% Start at the bottom with G=0. Normalize to G_s-F_s=1 at the surface.
rhs = @(z,y) [-bg.N2(z)*y(2)/bg.g; -bg.g*k^2*y(1)/bg.f0^2];
solution = ode45(rhs,bg.zDomain,[1;0],odeset("AbsTol",1e-13,"RelTol",1e-12));
fields = deval(solution,reference.z).';
reference.Fbb = fields(:,1)/(solution.y(2,end)-solution.y(1,end));
reference.Gbb = fields(:,2)/(solution.y(2,end)-solution.y(1,end));
end
