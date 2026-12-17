classdef IMGalerkinWorkflowTests < matlab.unittest.TestCase
    % Compare the public example against independent continuous solutions.

    properties (Access = private)
        example
        byGrid
        bySpace
        referenceErrors
    end

    methods (TestClassSetup)
        function runExampleAndRefinements(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            % Keep MPM's folder order when the installed package is active.
            if ~strcmp(which("IMVerticalGrid"),fullfile(root,"@IMVerticalGrid","IMVerticalGrid.m"))
                testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            end
            if ~strcmp(which("galerkinModesOnSharedGrid"),fullfile(root,"ExamplesV2","galerkinModesOnSharedGrid.m"))
                testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,"ExamplesV2")));
            end
            [testCase.byGrid,testCase.bySpace,testCase.referenceErrors,testCase.example] = IMGalerkinWorkflowTests.measureConvergence();
        end
    end

    methods (Test)
        function exampleUsesThePrescribedColumnAndAnomalies(testCase)
            r = testCase.example;
            bg = r.background;
            testCase.verifyEqual(bg.N2([-1000 -250 0])/bg.f0^2,[12.25 1 0.25],AbsTol=1e-13);
            testCase.verifyEqual(r.grid.nPoints,513);
            testCase.verifyEqual(r.grid.kind,"smoothedBandwidth");
            testCase.verifyEqual(r.diagnostics.impulseSampling,"resolved");
            testCase.verifyEqual([r.inversions.g0],[Inf -bg.g -bg.g/2]);
            testCase.verifyEqual(r.exact.Bs,[0 1]);
            % Independent antiderivative at interior and boundary samples.
            z = r.grid.z(1:64:end);
            integrand = @(s) bg.N2(s).*(1+s/bg.D).^2;
            correction = arrayfun(@(a) integral(integrand,a,0,AbsTol=1e-16),z)/bg.g;
            phi = [1 0]+correction;
            q = -r.kappa^2*phi-(bg.f0^2/bg.g)*2*(1+z/bg.D)/bg.D;
            testCase.verifyEqual(r.exact.phi(1:64:end,:),phi,AbsTol=5e-16);
            testCase.verifyEqual(r.exact.q(1:64:end,:),q,RelTol=1e-12);
            testCase.verifyEqual(r.J([1 end]),[1;2]);
        end

        function allMapsPreserveTheTrialSpaceAndItsWeakEquations(testCase)
            t = [testCase.byGrid;testCase.bySpace];
            testCase.verifyTrue(all(t.sharedGrid));
            testCase.verifyEqual(t.rank,t.requested);
            testCase.verifyEqual(t.surface,ones(height(t),1));
            testCase.verifyGreaterThan(min([t.internal;t.subinertial]),0);
            testCase.verifyEqual(t.surface+t.internal+t.subinertial,t.rank);
            testCase.verifyLessThan(max(t.reconstruction),1e-11);
            testCase.verifyLessThan(max(t.gram),1e-11);
            testCase.verifyLessThan(max(t.primitive),1e-10);
            testCase.verifyLessThan(max(t.weak),1e-11);
            testCase.verifyLessThan(max(t.traces),1e-10);
        end

        function fluxAndSurfaceShearConvergeUnderGridRefinement(testCase)
            t = testCase.byGrid;
            testCase.verifyLessThan(max(t.netFlux),1e-12);
            testCase.verifyLessThan(max(t.quadrature),1e-10);
            for name = unique(t.map).'
                rows = t(t.map==name,:);
                testCase.verifyEqual(rows.points,[129;257;513]);
                testCase.verifyLessThan(rows.flux(end),max(1e-10,0.01*rows.flux(1)));
                testCase.verifyLessThan(rows.flux(end),1e-7);
                testCase.verifyLessThan(rows.shear(end),0.12*rows.shear(1));
                testCase.verifyLessThan(rows.shear(end),0.02);
            end
        end

        function leadingModesMatchFinerPhysicalDepthSolutions(testCase)
            t = [testCase.byGrid;testCase.bySpace];
            testCase.verifyLessThan(max(testCase.referenceErrors),1e-7);
            testCase.verifyLessThan(max(t.depth),1e-5);
            testCase.verifyLessThan(max(t.wave),1e-5);
        end

        function inversionIsInvariantAndConvergesWithTheTrialSpace(testCase)
            t = testCase.byGrid;
            s = testCase.bySpace;
            testCase.verifyLessThan(max([t.spread;s.spread]),1e-9);
            testCase.verifyLessThan(max([t.spreadG;s.spreadG]),1e-9);
            testCase.verifyLessThan(max(t.phi),2e-4);
            testCase.verifyLessThan(max(t.G),0.002);
            testCase.verifyLessThan(max(t.bbF),1e-6);
            testCase.verifyLessThan(max(t.bbG),0.005);
            testCase.verifyLessThan(max(s.shear),0.01);
            testCase.verifyLessThan(s.phi(end),0.01*s.phi(1));
            testCase.verifyLessThan(s.G(end),0.05*s.G(1));
            testCase.verifyLessThan(s.bbF(end),0.01*s.bbF(1));
            testCase.verifyLessThan(s.bbG(end),0.05*s.bbG(1));
        end

        function sampleOnlyGridCannotSupplyTheSpectralCalculus(testCase)
            grid = testCase.example.grid;
            samples = IMVerticalGrid(z=grid.z,weights=grid.weights);
            testCase.verifyError(@() galerkinModesOnSharedGrid(grid=samples),"IMSolverSpectral:MissingCalculus");
        end
    end

    methods (Static)
        function [byGrid,bySpace,referenceErrors,example] = measureConvergence()
            % Reproduce the verification tables without rerunning any case.
            example = galerkinModesOnSharedGrid();
            bg = example.background;
            ref = referenceProfiles(bg,example.kappa);
            referenceErrors = [ref.hError ref.shapeError];
            names = ["depth" "WKB" "raw" "default" "50m" "custom"];
            rows = cell(6,3);
            counts = [129 257 513];
            for j = 1:numel(counts)
                grids = comparisonGrids(bg,counts(j));
                for i = 1:numel(grids)
                    if names(i) == "default" && counts(j) == example.grid.nPoints
                        run = example;
                    else
                        run = galerkinModesOnSharedGrid(grid=grids{i});
                    end
                    rows{i,j} = measure(run,ref,grids{i},names(i));
                end
            end
            byGrid = struct2table(vertcat(rows{:}));
            % Columns give internal, subinertial and additional impulse counts.
            counts = [2 1 2;5 2 4;8 3 6;14 6 6];
            rows = cell(size(counts,1),1);
            for j = 1:size(counts,1)
                run = galerkinModesOnSharedGrid(grid=example.grid,seedCounts=[1 counts(j,1:2)],nImpulse=counts(j,3));
                rows{j} = measure(run,ref,example.grid,"default");
            end
            bySpace = struct2table(vertcat(rows{:}));
        end
    end
end

function grids = comparisonGrids(bg,n)
metric = chebfun(@(z) 1+(1+z/bg.D).^2,bg.zDomain);
grids = {IMVerticalGrid.physicalDepth(bg.zDomain,n),IMVerticalGrid.wkb(bg,n), ...
    IMVerticalGrid.bandwidth(bg,n,smoothingLength=0),IMVerticalGrid.bandwidth(bg,n), ...
    IMVerticalGrid.bandwidth(bg,n,smoothingLength=50),IMVerticalGrid.fromMetric(metric,n)};
end

function row = measure(r,ref,grid,map)
% Check the actual nodes, map and physical weights used inside each solve.
space = r.space;
solver = r.seeds.solver;
[z,w] = solver.nativeQuadratureRule(grid.zDomain);
sameGrid = @(a) isequal(a.z,grid.z) && isequal(a.weights,grid.weights) && ...
    isequal(a.calculus.nativeCoordinate,grid.calculus.nativeCoordinate);
shared = isequal(z,grid.z) && isequal(w,grid.weights) && isequal(solver.xNative,flipud(grid.calculus.nativeCoordinate)) && ...
    sameGrid(r.impulse.grid) && sameGrid(space.grid) && sameGrid(r.waves.space.grid) && sameGrid(r.bb.space.grid);
n = grid.nPoints;
m = grid.weights/grid.D;
profiles = [ones(n,1) r.seeds.F(z) r.impulse.F(z)];
d = r.diagnostics;
counts = d.waveCounts;
row = struct(map=map,points=n,requested=size(profiles,2),rank=d.rank,surface=counts(1),internal=counts(2),subinertial=counts(3));
difference = space.reconstruct(space.project(profiles))-profiles;
row.reconstruction = max(vecnorm(sqrt(m).*difference)./vecnorm(sqrt(m).*profiles));
row.gram = norm(space.P'*(m.*space.P)-eye(space.nModes));
F = r.waves.F(z);
G = r.waves.G(z);
row.gram = max(row.gram,norm(F'*(m.*F)+ref.kD^2*(G'*(m.*G))-eye(space.nModes)));
derivative = space.primitive.differentiate()*r.waves.coefficients;
row.primitive = max(vecnorm(sqrt(m).*(grid.D*derivative-F)));
row.weak = max([d.waveResidual d.pvResidual d.boundaryResidual]);
row.traces = max([norm(G(1,:)),norm(r.bb.boundaryTraces.B-[0;1])]);
base = r.inversions(1);
row.spread = 0;
row.spreadG = 0;
row.phi = 0;
row.G = 0;
for s = r.inversions
    shared = shared && sameGrid(s.pv.space.grid);
    F = s.pv.F(z);
    row.gram = max(row.gram,norm(F'*(m.*F)-eye(space.nModes)));
    endpoints = s.pv.G(z([1 end]))*s.A+r.bb.G(z([1 end]))*s.Abb;
    row.traces = max([row.traces norm(endpoints(1,:)) norm(endpoints(2,:)-s.phi(end,:)-r.exact.Bs)]);
    row.spread = max(row.spread,max(vecnorm(sqrt(m).*(s.phi-base.phi))./vecnorm(sqrt(m).*base.phi)));
    row.spreadG = max(row.spreadG,max(vecnorm(sqrt(m).*(s.G-base.G))));
    row.phi = max(row.phi,max(vecnorm(sqrt(m).*(s.phi-r.exact.phi))./vecnorm(sqrt(m).*r.exact.phi)));
    row.G = max(row.G,max(vecnorm(sqrt(m).*(s.G-r.exact.G))));
end
row.sharedGrid = shared;
row.shear = max(d.surfaceShearError);
row.netFlux = abs(grid.D*space.project(ones(n,1))'*r.fluxCoefficients-1);
b = integrateDerivative(grid,space,3*n);
coarse = integrateDerivative(grid,space,2*n);
row.flux = norm(r.fluxCoefficients-b)/norm(b);
row.quadrature = norm(b-coarse)/norm(b);
[row.depth,row.wave] = waveErrors(r.waves,ref);
row.bbF = norm(sqrt(ref.m).*(r.bb.F(ref.z)-ref.Fbb))/norm(sqrt(ref.m).*ref.Fbb);
row.bbG = norm(sqrt(ref.m).*(r.bb.GInterior(ref.z)-ref.Gbb))/norm(sqrt(ref.m).*ref.Gbb);
end

function reference = referenceProfiles(bg,k)
% A physical-depth comparison rule independent of every trial grid.
[z,w] = legpts(321,bg.zDomain);
reference.z = z(:);
reference.m = w(:)/bg.D;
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
[reference.hError,reference.shapeError] = waveErrors(coarse,reference);

% Start at the bottom with G=0. Normalize to G_s-F_s=1 at the surface.
rhs = @(z,y) [-bg.N2(z)*y(2)/bg.g; -bg.g*k^2*y(1)/bg.f0^2];
solution = ode45(rhs,bg.zDomain,[1;0],odeset("AbsTol",1e-13,"RelTol",1e-12));
fields = deval(solution,reference.z).';
reference.Fbb = fields(:,1)/(solution.y(2,end)-solution.y(1,end));
reference.Gbb = fields(:,2)/(solution.y(2,end)-solution.y(1,end));
end

function [hError,shapeError] = waveErrors(waves,ref)
% Match each reference independently by normalized wave-energy overlap.
evaluate = @(modes) [sqrt(ref.m).*modes.F(ref.z); ref.kD*sqrt(ref.m).*modes.G(ref.z)];
target = evaluate(ref.waves);
candidate = evaluate(waves);
overlap = (target./vecnorm(target))'*(candidate./vecnorm(candidate));
overlap(ref.waves.modeInfo.branch ~= waves.modeInfo.branch.') = 0;
[best,index] = max(abs(overlap),[],2);
assert(all(best > 0.9) && numel(unique(index)) == numel(index),"Leading wave matches must be unambiguous.");
phase = sign(diag(overlap(:,index)))';
hError = max(abs(waves.h(index)./ref.waves.h-1));
shapeError = max(vecnorm(candidate(:,index).*phase-target)./vecnorm(target));
end

function b = integrateDerivative(grid,space,n)
[z,w] = legpts(n,grid.zDomain);
P = grid.calculus.interpolationMatrix(z(:))*space.P;
Jz = 2*(z(:)+grid.D)/grid.D^2;
b = P'*(w(:).*Jz)/grid.D;
end
