classdef IMDirectGalerkinWorkflowTests < matlab.unittest.TestCase
    % Verify the direct two-element workflow on an analytic free-surface column.

    properties (Access = private)
        example
        reference
        baseline
    end

    methods (TestClassSetup)
        function runExample(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            if ~strcmp(which("IMVerticalGrid"),fullfile(root,"@IMVerticalGrid","IMVerticalGrid.m"))
                testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            end
            if ~strcmp(which("directGalerkinModes"),fullfile(root,"ExamplesV2","directGalerkinModes.m"))
                testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,"ExamplesV2")));
            end
            r = directGalerkinModes();
            testCase.example = r;
            testCase.reference = galerkinReferenceProfiles(r.background,r.solutions(2).kappa,-250);
            testCase.baseline = measureDirect(r,2,testCase.reference,"raw");
        end
    end

    methods (Test)
        function automaticAndExplicitSpacesGiveTheSameSolutions(testCase)
            r = testCase.example;
            d = r.space.diagnostics;
            testCase.verifyEqual(r.space.grid.interfaces,-250,AbsTol=1e-9);
            testCase.verifyEqual(d.degree,[136 20]);
            testCase.verifyEqual(d.quadraturePoints,[1536 512]);
            testCase.verifyEqual(r.space.nModes,157);
            testCase.verifyEqual(r.diagnostics.kappa,[1e-5;1e-4;1e-3]);
            testCase.verifyEqual(r.diagnostics.surface,ones(3,1));
            testCase.verifyGreaterThan(min([r.diagnostics.internal;r.diagnostics.subinertial]),0);
            testCase.verifyEqual(r.diagnostics.internal+r.diagnostics.subinertial,156*ones(3,1));
            space = IMGalerkinSpace.piecewiseChebyshev(r.background,interfaces=-250,degree=[136 20], ...
                quadraturePoints=[1536 512],smoothingLength=0);
            explicit = directGalerkinModes(space=space,kappa=1e-4);
            s = r.solutions(2);
            testCase.verifyEqual(explicit.solutions.phi,s.phi,AbsTol=1e-10);
            % GInterior comes from the shear. The bottom Lobatto rows are
            % sensitive to roundoff. Check volume and boundary data separately.
            delta = explicit.solutions.G-s.G;
            rmsError = vecnorm(sqrt(space.grid.weights/space.grid.D).*delta);
            testCase.verifyLessThan(max(rmsError),1e-9);
            testCase.verifyLessThan(max(abs(delta),[],"all"),1e-6);
            edges = space.grid.zDomain(:);
            traces = explicit.pv.G(edges)*explicit.solutions.A+explicit.solutions.bb.G(edges)*explicit.solutions.Abb;
            testCase.verifyEqual(traces,[0 0;s.phi(end,:)+r.exact.Bs],AbsTol=1e-10);
            testCase.verifyEqual(explicit.solutions.waves.h,s.waves.h,AbsTol=1e-9);
            testCase.verifyEqual(explicit.fluxCoefficients,r.fluxCoefficients,AbsTol=1e-10);
        end

        function physicalInversionPreservesTheColumnAndEndpointAnomalies(testCase)
            r = testCase.example;
            bg = r.background;
            z = r.space.grid.z;
            % Check the manufactured streamfunction by independent quadrature.
            samples = [1:256:numel(z) numel(z)];
            integrand = @(s) bg.N2(s).*(1+s/bg.D).^2;
            correction = arrayfun(@(a) integral(integrand,a,0,AbsTol=1e-16),z(samples))/bg.g;
            testCase.verifyEqual(r.exact.phi(samples,:),[1 0]+correction,AbsTol=5e-16);
            testCase.verifyEqual(r.exact.Bs,[0 1]);
            testCase.verifyLessThan(r.fluxBalanceError,1e-12);
            testCase.verifyLessThan(max(r.diagnostics.phiError),1e-8);
            testCase.verifyLessThan(max(r.diagnostics.displacementError),1e-8);
            for j = 1:numel(r.solutions)
                s = r.solutions(j);
                edges = r.pv.G(z([1 end]))*s.A+s.bb.G(z([1 end]))*s.Abb;
                testCase.verifyEqual(edges,[0 0;s.phi(end,:)+r.exact.Bs],AbsTol=1e-11);
                column = r.space.grid.integrate(s.q+s.kappa^2*s.phi);
                testCase.verifyEqual((bg.g/bg.f0^2)*column,-edges(2,:),AbsTol=1e-7);
                if j == 2
                    spread = testCase.baseline.spread;
                    spreadG = testCase.baseline.spreadG;
                else
                    [spread,spreadG] = inversionSpread(r,j);
                end
                testCase.verifyLessThan(spread,1e-8);
                testCase.verifyLessThan(spreadG,1e-8);
            end
        end

        function leadingWavesAndUnitResponseMatchIndependentSolutions(testCase)
            ref = testCase.reference;
            row = testCase.baseline;
            testCase.verifyLessThan(max(ref.hError,ref.shapeError),1e-7);
            testCase.verifyLessThan(max(row.depth,row.wave),1e-7);
            testCase.verifyLessThan(max(row.bbF,row.bbG),1e-8);
            testCase.verifyLessThan(row.mixError,1e-8);
        end

        function degreeControlsShearEvenWithSmallWeakResiduals(testCase)
            grid = testCase.example.space.grid;
            coarse = measureSpace(grid,[68 10],testCase.reference,"raw");
            base = testCase.baseline;
            fine = measureSpace(grid,[176 24],testCase.reference,"raw");
            testCase.verifyGreaterThan(coarse.shear,0.01);
            testCase.verifyLessThan(base.shear,5e-6);
            testCase.verifyLessThan(base.field,5e-7);
            testCase.verifyLessThan(base.primitive,2e-7);
            testCase.verifyLessThan(fine.shear,0.02*base.shear);
            testCase.verifyLessThan(fine.field,0.02*base.field);
            testCase.verifyLessThan(fine.primitive,0.02*base.primitive);
            for row = [coarse base fine]
                testCase.verifyLessThan(row.weak,1e-11);
                testCase.verifyLessThan(row.flux,1e-10);
                testCase.verifyLessThan(row.netFlux,1e-12);
                testCase.verifyEqual(row.surface+row.internal+row.subinertial+row.uncertain,row.captured,AbsTol=1e-12);
            end
            testCase.verifyEqual(base.captured,1,AbsTol=1e-9);
            testCase.verifyEqual(fine.captured,1,AbsTol=1e-9);
            testCase.verifyLessThan(fine.uncertain,1e-6);
            testCase.verifyEqual([base.surface base.internal base.subinertial], ...
                [fine.surface fine.internal fine.subinertial],AbsTol=1e-6);
        end

        function quadratureAndSmoothingPreserveTheResolvedProjection(testCase)
            bg = testCase.example.background;
            base = testCase.baseline;
            doubleGrid = IMCompositeVerticalGrid.bandwidth(bg,interfaces=-250,nPoints=[3072 1024],smoothingLength=0);
            filtered = IMCompositeVerticalGrid.bandwidth(bg,interfaces=-250,nPoints=[1536 512],smoothingLength=50);
            doubled = measureSpace(doubleGrid,[136 20],testCase.reference,"raw");
            smooth = measureSpace(filtered,[136 20],testCase.reference,"50m");
            testCase.verifyEqual(doubled.shear,base.shear,RelTol=1e-3);
            for row = [doubled smooth]
                testCase.verifyLessThan(row.flux,1e-10);
                testCase.verifyLessThan(row.shear,5e-6);
                testCase.verifyLessThan(row.mixError,1e-8);
                testCase.verifyEqual([row.captured row.surface row.internal row.subinertial], ...
                    [base.captured base.surface base.internal base.subinertial],AbsTol=1e-6);
            end
        end

        function branchEnergiesRemainDistinctAtRoundedInertialFrequencies(testCase)
            bg = testCase.example.background;
            k = 1e-16;
            ref = galerkinReferenceProfiles(bg,k,-250);
            waves = testCase.example.space.solveEVP(IMInternalModes.waveModesAtWavenumber(bg,k=k));
            testCase.verifyEqual(waves.frequency,abs(bg.f0)*ones(size(waves.h)));
            energy = branchEnergy(waves,ref,ref.probe(:,1),ref.probe(:,2));
            testCase.verifyEqual(energy(1),1,AbsTol=1e-8);
            testCase.verifyEqual(energy(2:5),[0;0.3;0.7;0],AbsTol=1e-8);
        end
    end

    methods (Static)
        function results = measureConvergence()
            % Reproduce the direct refinement tables in GalerkinVerification.md.
            run = directGalerkinModes(kappa=1e-4);
            bg = run.background;
            ref = galerkinReferenceProfiles(bg,run.solutions.kappa,-250);
            results.referenceErrors = [ref.hError ref.shapeError];
            grid = run.space.grid;
            degrees = [68 10;120 16;128 18;136 20;144 22;176 24];
            rows = cell(size(degrees,1),1);
            for j = 1:numel(rows)
                if isequal(degrees(j,:),run.space.diagnostics.degree)
                    rows{j} = measureDirect(run,1,ref,"raw");
                else
                    rows{j} = measureSpace(grid,degrees(j,:),ref,"raw");
                end
            end
            results.byDegree = struct2table(vertcat(rows{:}));

            % Reuse the fixed-grid results where the two studies intersect.
            counts = [384 128;768 256;1536 512;3072 1024];
            indices = [4 6];
            qRows = cell(size(counts,1),numel(indices));
            for j = 1:size(counts,1)
                if isequal(counts(j,:),run.space.diagnostics.quadraturePoints)
                    qRows(j,:) = rows(indices).';
                    continue
                end
                qGrid = IMCompositeVerticalGrid.bandwidth(bg,interfaces=grid.interfaces,nPoints=counts(j,:),smoothingLength=0);
                for i = 1:numel(indices)
                    qRows{j,i} = measureSpace(qGrid,degrees(indices(i),:),ref,"raw");
                end
            end
            results.byQuadrature = struct2table(vertcat(qRows{:}));

            % Keep the same split and counts when changing the coordinate.
            n = run.space.diagnostics.quadraturePoints;
            lower = [bg.zDomain(1) -250];
            upper = [-250 bg.zDomain(2)];
            depth = IMCompositeVerticalGrid([IMVerticalGrid.physicalDepth(lower,n(1)) IMVerticalGrid.physicalDepth(upper,n(2))]);
            N = @(z) sqrt(bg.N2(z));
            wkb = IMCompositeVerticalGrid([IMVerticalGrid.fromMetric(chebfun(N,lower),n(1)) IMVerticalGrid.fromMetric(chebfun(N,upper),n(2))]);
            filtered = IMCompositeVerticalGrid.bandwidth(bg,interfaces=-250,nPoints=n,smoothingLength=50);
            mapRows = cell(4,numel(indices));
            for i = 1:numel(indices)
                degree = degrees(indices(i),:);
                mapRows{1,i} = rows{indices(i)};
                mapRows{2,i} = measureSpace(filtered,degree,ref,"50m");
                mapRows{3,i} = measureSpace(depth,degree,ref,"depth");
                mapRows{4,i} = measureSpace(wkb,degree,ref,"WKB");
            end
            results.byMap = struct2table(vertcat(mapRows{:}));
        end
    end
end

function row = measureSpace(grid,degree,ref,map)
space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=degree);
run = directGalerkinModes(space=space,kappa=ref.kD/grid.D);
row = measureDirect(run,1,ref,map);
end

function row = measureDirect(r,index,ref,map)
space = r.space;
grid = space.grid;
s = r.solutions(index);
w = s.waves;
d = space.diagnostics;
row = struct(map=map,lowerDegree=d.degree(1),upperDegree=d.degree(2),lowerPoints=d.quadraturePoints(1), ...
    upperPoints=d.quadraturePoints(2),dimension=space.nModes,uncertainSigns=nnz(~w.diagnostics.depthSignResolved));
row.weak = max([w.diagnostics.weakResidual r.pv.diagnostics.weakResidual s.bb.diagnostics.weakResidual]);

% Project on the Lobatto grid. Check all three fields and the integrated
% flux against continuous expressions on separate physical-depth nodes.
L = r.scaleHeight;
F = exp(ref.z/L);
G = L/grid.D*(F-exp(-grid.D/L));
a = space.project(exp(grid.z/L));
P = grid.calculus.interpolationMatrix(ref.z)*space.P;
rmsDepth = @(v) vecnorm(sqrt(ref.m).*v);
row.field = rmsDepth(P*a-F)/rmsDepth(F);
row.shear = rmsDepth(grid.calculus.interpolateDerivative(space.Pz*a,ref.z)-F/L)/rmsDepth(F/L);
row.primitive = rmsDepth(space.primitive.evaluate(ref.z)*a-G)/rmsDepth(G);
b = P'*(ref.m.*(F/L));
row.flux = norm(r.fluxCoefficients-b)/norm(b);
row.netFlux = r.fluxBalanceError;
row.phi = r.diagnostics.phiError(index);
row.G = r.diagnostics.displacementError(index);
row.bbF = rmsDepth(s.bb.F(ref.z)-ref.Fbb)/rmsDepth(ref.Fbb);
row.bbG = rmsDepth(s.bb.GInterior(ref.z)-ref.Gbb)/rmsDepth(ref.Gbb);
[row.depth,row.wave] = galerkinWaveErrors(w,ref);
[row.spread,row.spreadG] = inversionSpread(r,index);

% Measure the exponential and a known 30:70 mixture independently.
energy = branchEnergy(w,ref,[F ref.probe(:,1)],[G ref.probe(:,2)]);
row.captured = energy(1,1);
row.surface = energy(2,1);
row.internal = energy(3,1);
row.subinertial = energy(4,1);
row.uncertain = energy(5,1);
row.mixError = max(abs(energy(:,2)-[1;0;0.3;0.7;0]));
end

function energy = branchEnergy(waves,ref,F,G)
c = waves.F(ref.z)'*(ref.m.*F)+ref.kD^2*waves.G(ref.z)'*(ref.m.*G);
power = abs(c).^2./(ref.m.'*(abs(F).^2+ref.kD^2*abs(G).^2));
resolved = waves.diagnostics.depthSignResolved(:);
branch = waves.modeInfo.branch;
energy = [sum(power,1);sum(power(resolved & branch=="surface",:),1); ...
    sum(power(resolved & branch=="internal",:),1);sum(power(resolved & branch=="subinertial",:),1);sum(power(~resolved,:),1)];
end

function [spread,spreadG] = inversionSpread(r,index)
bg = r.background;
z = r.space.grid.z;
s = r.solutions(index);
rmsDepth = @(v) vecnorm(sqrt(r.space.grid.weights/bg.D).*v);
spread = 0;
spreadG = 0;
for g0 = [Inf -bg.g/2]
    pv = r.space.solveEVP(IMInternalModes.geostrophicAPVModes(bg,g0=g0,gd=Inf));
    mu = pv.inversionFactors(s.kappa);
    A = -(pv.coefficients'*r.space.project(s.q))./mu.';
    Abb = r.exact.Bs-pv.boundaryTraces.B(2,:)*A;
    phi = pv.F(z)*A+s.bb.F(z)*Abb;
    G = pv.GInterior(z)*A+s.bb.GInterior(z)*Abb;
    spread = max(spread,max(rmsDepth(phi-s.phi)./rmsDepth(s.phi)));
    spreadG = max(spreadG,max(rmsDepth(G-s.G)));
end
end
