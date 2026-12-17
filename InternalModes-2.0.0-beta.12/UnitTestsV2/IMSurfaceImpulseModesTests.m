classdef IMSurfaceImpulseModesTests < matlab.unittest.TestCase
    % Independent checks of the decaying surface-impulse response.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function integerCosineExpansionConvergesToLeadingSubspace(testCase)
            grid = IMVerticalGrid.physicalDepth([-1200 0],257);
            D = grid.D;
            K = 0.014;
            impulse = IMSurfaceImpulseModes(grid,nModes=2);
            lambda = impulse.responseEigenvalues*D/K;
            [z,w] = legpts(640,grid.zDomain);
            rootWeight = sqrt(w(:)/D);
            target = rootWeight.*impulse.F(z);

            % Integrate the products of the decaying impulse amplitudes
            % analytically in time using every integer diffusion mode.
            counts = [32 256];
            spectralError = zeros(size(counts));
            subspaceError = zeros(size(counts));
            for k = 1:numel(counts)
                index = 1:counts(k);
                rates = K*(pi*index/D).^2;
                surfaceAmplitude = sqrt(2)*ones(size(index))/D;
                covariance = D*(surfaceAmplitude.'*surfaceAmplitude)./(rates.'+rates);
                [vectors,spectrum] = eig(covariance,"vector");
                [spectrum,order] = sort(spectrum,"descend");
                spectralError(k) = max(abs(spectrum(1:2).'./lambda-1));

                % Compare spans independently of eigenvector signs.
                cosines = sqrt(2)*cos((pi*z/D)*index);
                reference = rootWeight.*(cosines*vectors(:,order(1:2)));
                subspaceError(k) = norm(target-reference*(reference'*target),2);
            end
            testCase.verifyLessThan(spectralError(2),spectralError(1));
            testCase.verifyLessThan(spectralError(2),3e-5);
            testCase.verifyLessThan(subspaceError(2),subspaceError(1));
            testCase.verifyLessThan(subspaceError(2),6e-3);
        end

        function continuousProfilesHaveUnitDepthRMSAndZeroMean(testCase)
            grid = IMVerticalGrid.physicalDepth([-4000 0],1025);
            impulse = IMSurfaceImpulseModes(grid,nModes=8);
            testCase.verifyEqual(impulse.nModes,8);
            testCase.verifyEqual(impulse.normalization,"rmsF");
            testCase.verifyEqual(impulse.constant,ones(grid.nPoints,1));
            % Independent Gauss rule with z = -D*t^4 concentrates samples
            % near the surface while preserving the physical depth measure.
            [t,w] = legpts(192,[0 1]);
            weights = w(:).*4.*t.^3;
            F = impulse.F(-grid.D*t.^4);
            testCase.verifyEqual(weights.'*F,zeros(1,8),AbsTol=1e-10);
            testCase.verifyEqual(F'*(weights.*F),eye(8),AbsTol=1e-9);
        end

        function capturedFractionUsesTheInfiniteTrace(testCase)
            grid = IMVerticalGrid.physicalDepth([-4000 0],1025);
            short = IMSurfaceImpulseModes(grid,nModes=4);
            long = IMSurfaceImpulseModes(grid,nModes=8);
            lambda = long.responseEigenvalues;
            testCase.verifySize(lambda,[1 8]);
            testCase.verifyGreaterThan(lambda,zeros(1,8));
            testCase.verifyTrue(all(diff(lambda)<0));
            % Sum of the dimensionless diagonal 1/(pi*n)^2 is 1/6.
            testCase.verifyEqual(long.capturedFraction,6*cumsum(lambda),AbsTol=1e-14);
            testCase.verifyLessThan(long.capturedFraction(end),1);
            testCase.verifyEqual(long.capturedFraction(1:4),short.capturedFraction,AbsTol=1e-12);
            testCase.verifyGreaterThan(long.capturedFraction(end),short.capturedFraction(end));
            testCase.verifyEqual(long.shearLengths,grid.D*lambda,RelTol=1e-13);
            testCase.verifyEqual(long.shearLengths,[517.71 98.86 29.67 11.06 4.71 2.20 1.10 0.58],AbsTol=0.005);
        end

        function shiftedAndScaledColumnsPreserveProfilesAndFluxes(testCase)
            grid = IMVerticalGrid.physicalDepth([-4000 0],513);
            shifted = IMVerticalGrid.physicalDepth([-1350 -350],513);
            deep = IMSurfaceImpulseModes(grid,nModes=8);
            shallow = IMSurfaceImpulseModes(shifted,nModes=8);
            fraction = [1;0.75;0.2;0.03;0];
            z = -grid.D*fraction;
            query = shifted.zDomain(2)-shifted.D*fraction;
            F = shallow.F(query);
            Fz = shallow.F(query,derivativeOrder=1);
            testCase.verifyEqual(shallow.responseEigenvalues,deep.responseEigenvalues,RelTol=1e-12);
            testCase.verifyEqual(shallow.shearLengths,deep.shearLengths/4,RelTol=1e-12);
            testCase.verifyEqual(F,deep.F(z),AbsTol=1e-10);
            testCase.verifyEqual(Fz,4*deep.F(z,derivativeOrder=1),AbsTol=1e-10);
            testCase.verifyGreaterThan(F(end,:),zeros(1,8));
            testCase.verifyEqual(Fz(1,:),zeros(1,8),AbsTol=1e-12);
            % The surface trace is more sensitive to the cosine tail than
            % the response eigenvalues or the depth-integrated norms.
            testCase.verifyEqual(Fz(end,:).*shallow.shearLengths,F(end,:),RelTol=1e-8);

            inside = query(2:end-1);
            h = 1e-5*shifted.D;
            central = (shallow.F(inside+h)-shallow.F(inside-h))/(2*h);
            testCase.verifyEqual(Fz(2:end-1,:),central,AbsTol=1e-8,RelTol=1e-6);
        end

        function samplingRefinementChangesOnlyTheDiscreteApproximation(testCase)
            % Reconstruct the coarse and fine samples at common depths. The
            % analytic profiles and the two diffusion expansions stay fixed.
            [t,w] = legpts(200,[0 1]);
            rootWeight = sqrt(4*t.^3.*w(:));
            query = -4000*t.^4;
            errors = zeros(2,4);
            counts = [33 513];
            for k = 1:2
                grid = IMVerticalGrid.physicalDepth([-4000 0],counts(k));
                impulse = IMSurfaceImpulseModes(grid,nModes=4);
                exact = impulse.F(query);
                samples = impulse.F(grid.z);
                sampled = grid.calculus.interpolationMatrix(query)*samples;
                [U,~] = qr(rootWeight.*exact,"econ");
                [V,~] = qr(rootWeight.*sampled,"econ");
                sampling = impulse.diagnostics.sampling;
                errors(k,:) = [norm(U-V*(V'*U),2) norm(sampling.mean,inf) sampling.gramError max(sampling.surfaceShearError)];
                if k == 1
                    coarse = impulse;
                    testCase.verifyEqual(sampling.status,"underresolved");
                else
                    testCase.verifyEqual(sampling.status,"resolved");
                    testCase.verifyEqual(impulse.responseEigenvalues,coarse.responseEigenvalues,RelTol=1e-12);
                    testCase.verifyEqual(exact,coarse.F(query),AbsTol=1e-11);
                end
            end
            testCase.verifyLessThan(errors(2,:),errors(1,:));
            testCase.verifyLessThan(errors(2,4),1e-3);
            testCase.verifyGreaterThan(errors(1,4),0.1);
            strict = IMSurfaceImpulseModes(grid,nModes=4,samplingTolerance=1e-4);
            testCase.verifyEqual(strict.diagnostics.sampling.status,"underresolved");
            testCase.verifyEqual(strict.sampledProfiles,impulse.sampledProfiles,AbsTol=1e-11);
        end

        function sixteenProfilesSeparateSpectrumAndSamplingErrors(testCase)
            grid = IMVerticalGrid.physicalDepth([-4000 0],513);
            impulse = IMSurfaceImpulseModes(grid,nModes=16);
            evidence = impulse.diagnostics.spectrum;
            testCase.verifyEqual(evidence.status,"converged");
            testCase.verifyLessThan(max(evidence.relativeEigenvalueChange),1e-9);
            testCase.verifyLessThan(evidence.subspaceError,1e-8);
            testCase.verifyLessThan(evidence.gramError,1e-8);
            testCase.verifyLessThan(max(evidence.surfaceConditionError),1e-7);
            testCase.verifyLessThan(abs(evidence.traceDeficit),1e-11);
            testCase.verifyEqual(impulse.capturedFraction(end),0.9999678948,AbsTol=1e-9);

            % The sampled columns are deliberately underresolved. The
            % subsequent weighted QR can still produce an orthonormal span.
            F = impulse.sampledProfiles;
            sampling = impulse.diagnostics.sampling;
            testCase.verifyEqual(sampling.status,"underresolved");
            testCase.verifyEqual(sampling.mean,grid.integrate(F)/grid.D,AbsTol=1e-13);
            testCase.verifyEqual(sampling.gramError,norm(F'*(grid.weights.*F)/grid.D-eye(16),2),AbsTol=1e-13);
            testCase.verifyGreaterThan(sampling.surfaceShearError(end),0.3);
            testCase.verifyGreaterThan(sampling.gramError,1e-2);
            space = IMGalerkinSpace(grid,[impulse.constant F]);
            testCase.verifyEqual(space.nModes,17);
            testCase.verifyLessThan(space.diagnostics.orthogonalityError,1e-12);
        end

        function gridChoiceDoesNotChangeTheRankedProfiles(testCase)
            domain = [-1000 0];
            background = IMBackground(N2=@(z) 1e-5+5e-5*exp(z/300),zDomain=domain,surfaceCondition="freeSurface");
            n = 65;
            grids = {IMVerticalGrid.wkb(background,n),IMVerticalGrid.bandwidth(background,n,smoothingLength=0), ...
                IMVerticalGrid.bandwidth(background,n),IMVerticalGrid.bandwidth(background,n,smoothingLength=180), ...
                IMVerticalGrid.fromMetric(chebfun(@(z) exp(z/500),domain),n)};
            reference = IMSurfaceImpulseModes(IMVerticalGrid.physicalDepth(domain,n),nModes=6);
            for k = 1:numel(grids)
                grid = grids{k};
                impulse = IMSurfaceImpulseModes(grid,nModes=3);
                sameDepths = reference.F(grid.z);
                testCase.verifyEqual(impulse.sampledProfiles,sameDepths(:,1:3),AbsTol=1e-10);
                testCase.verifyEqual(impulse.responseEigenvalues,reference.responseEigenvalues(1:3),RelTol=1e-12);
                slopes = grid.calculus.differentiate(impulse.sampledProfiles);
                errors = abs(impulse.shearLengths.*slopes(end,:)./impulse.sampledProfiles(end,:)-1);
                testCase.verifyEqual(impulse.diagnostics.sampling.surfaceShearError,errors,AbsTol=1e-12);
            end
        end

        function profilesCombineWithWavesOnTheSameGrid(testCase)
            background = IMBackground(N2=@(z) 1e-5+5e-5*exp(z/300),zDomain=[-1000 0],surfaceCondition="freeSurface");
            grid = IMVerticalGrid.bandwidth(background,129);
            solver = IMSolverSpectral(grid=grid);
            evp = IMInternalModes.waveModesAtWavenumber(background,k=1e-4);
            waves = solver.solveEVP(evp,branch="internal",nModes=5);
            impulse = IMSurfaceImpulseModes(grid,nModes=3);
            X = [impulse.constant waves.F(grid.z) impulse.F(grid.z)];
            space = IMGalerkinSpace(grid,X);
            testCase.verifyEqual(space.nModes,9);
            testCase.verifyEqual(space.reconstruct(space.project(X)),X,AbsTol=1e-11);
            testCase.verifyEqual(space.Pz(:,1),zeros(grid.nPoints,1));
            testCase.verifyEqual(grid.D*space.primitive.differentiate(),space.P,AbsTol=1e-11);
            testCase.verifyError(@() IMGalerkinSpace(grid,[X impulse.constant]),"IMGalerkinSpace:RankDeficient");
        end

        function emptyCountsAndUnsupportedInputsAreExplicit(testCase)
            grid = IMVerticalGrid.physicalDepth([-1000 0],33);
            none = IMSurfaceImpulseModes(grid,nModes=0);
            testCase.verifySize(none.F(grid.z),[grid.nPoints 0]);
            testCase.verifySize(none.F([-200;0],derivativeOrder=1),[2 0]);
            testCase.verifyEmpty(none.responseEigenvalues);
            testCase.verifyEmpty(none.capturedFraction);
            testCase.verifyEqual(none.constant,ones(grid.nPoints,1));
            testCase.verifyError(@() none.F(1),"IMSurfaceImpulseModes:OutsideDomain");
            testCase.verifyError(@() IMSurfaceImpulseModes(grid),"IMSurfaceImpulseModes:MissingModeCount");
            geometry = IMVerticalGrid(z=grid.z,weights=grid.weights);
            testCase.verifyError(@() IMSurfaceImpulseModes(geometry,nModes=1),"IMSurfaceImpulseModes:MissingCalculus");
            testCase.verifyError(@() IMSurfaceImpulseModes(grid,nModes=48),"IMSurfaceImpulseModes:UnresolvedSpectrum");
            testCase.verifyError(@() IMSurfaceImpulseModes(grid,nModes=1000),"IMSurfaceImpulseModes:UnresolvedSpectrum");
        end
    end
end
