classdef IMGalerkinSolverTests < matlab.unittest.TestCase
    % Check the shared space, the scope of the weak solvers and limiting cases.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function sharedSpaceKeepsAllDirectionsAcrossSurfaceWeights(testCase)
            N2 = @(z) 4e-10+1e-5*(1-tanh((z+120)/12));
            bg = IMBackground(N2=N2,zDomain=[-1000 0],surfaceCondition="freeSurface");
            grid = IMVerticalGrid.bandwidth(bg,257,smoothingLength=0);
            k = 1e-5;
            evp = IMInternalModes.waveModesAtWavenumber(bg,k=k);
            seeds = IMSolverSpectral(grid=grid).solveEVP(evp,branch=["surface" "internal" "subinertial"],nModes=[1 5 2]);
            impulse = IMSurfaceImpulseModes(grid,nModes=6);
            space = IMGalerkinSpace(grid,[impulse.constant seeds.F(grid.z) impulse.sampledProfiles]);
            waves = space.solveEVP(evp);
            testCase.verifyEqual(waves.nColumns,15);
            testCase.verifyEqual(unique(waves.modeInfo.branch),["internal";"subinertial";"surface"]);
            testCase.verifyLessThan(waves.diagnostics.orthogonalityError,1e-12);
            testCase.verifyLessThan(max(waves.diagnostics.weakResidual),1e-12);
            testCase.verifyEqual(grid.D*space.primitive.differentiate()*waves.coefficients,waves.F(grid.z),AbsTol=5e-10);

            problem = IMGeostrophicZeroAPVModes.atWavenumber(bg,k,endpoints="surface");
            bb = space.solveGeostrophicZeroAPVModes(problem);
            % For q = -k^2, B = -1 the exact streamfunction is the constant.
            % Also compare the inverse on every direction of the shared space.
            for g0 = [Inf -bg.g -N2(0)*15]
                pv = space.solveEVP(IMInternalModes.geostrophicAPVModes(bg,g0=g0,gd=Inf));
                testCase.verifyEqual(pv.nColumns,space.nModes);
                testCase.verifyLessThan(pv.diagnostics.orthogonalityError,1e-12);
                testCase.verifyLessThan(max(pv.diagnostics.weakResidual),1e-12);
                response = pv.coefficients-bb.coefficients*pv.boundaryTraces.B(2,:);
                inverse = (response./pv.inversionFactors(k))*pv.coefficients';
                constant = space.P*(k^2*inverse(:,1)-bb.coefficients);
                testCase.verifyEqual(constant,ones(size(grid.z)),AbsTol=1e-8);
                if isinf(g0)
                    reference = inverse;
                else
                    testCase.verifyLessThan(norm(inverse-reference)/norm(reference),1e-9);
                end
                if g0 < 0 && g0 > -bg.g
                    testCase.verifyTrue(any(pv.diagnostics.usedColumnBalance));
                end
            end
        end

        function offGridDerivativesFollowTheMappedInterpolants(testCase)
            grid = IMVerticalGrid.fromMetric(chebfun(@(z) exp(z),[-4 0]),9);
            bg = IMBackground.constantStratification(zDomain=grid.zDomain,surfaceCondition="freeSurface");
            space = IMGalerkinSpace(grid,[ones(size(grid.z)),grid.z]);
            waves = space.solveEVP(IMInternalModes.waveModesAtWavenumber(bg,k=0.1));
            z = [-3.3;-1.8;-0.2];
            dz = 1e-5;
            testCase.verifyEqual(waves.Gz(z),(waves.G(z+dz)-waves.G(z-dz))/(2*dz),AbsTol=2e-8);
            testCase.verifyEqual(waves.Fz(z),(waves.F(z+dz)-waves.F(z-dz))/(2*dz),AbsTol=2e-8);
            testCase.verifyGreaterThan(norm(waves.F(z)-grid.D*waves.Gz(z)),1e-3);
        end

        function criticalAndSlowWavesKeepTheirProfiles(testCase)
            grid = IMVerticalGrid.physicalDepth([-1 0],17);
            x = grid.z+1;
            centered = 1-2*x;
            space = IMGalerkinSpace(grid,centered);
            critical = IMBackground.constantStratification(N0=1,rotationRate=0.5,latitude=90,zDomain=grid.zDomain,surfaceCondition="freeSurface");
            evp = IMInternalModes.waveModesAtWavenumber(critical,k=1);
            waves = space.solveEVP(evp);
            testCase.verifyEqual(waves.h,0);
            testCase.verifyEqual(waves.modeInfo.branch,"zeroDepth");
            testCase.verifyFalse(waves.diagnostics.depthSignResolved);
            withSurface = IMGalerkinSpace(grid,[ones(size(x)),centered]);
            testCase.verifyEqual(withSurface.solveEVP(evp).modeInfo.branch,["surface";"zeroDepth"]);
            slow = IMBackground.constantStratification(N0=1e-12,rotationRate=0.5,latitude=90,zDomain=grid.zDomain,surfaceCondition="freeSurface");
            k = 1e10;
            waves = space.solveEVP(IMInternalModes.waveModesAtWavenumber(slow,k=k));
            testCase.verifyEqual(waves.modeInfo.branch,"subinertial");
            testCase.verifyEqual(waves.frequency,sqrt((10+k^2*1e-24)/(10+k^2)),RelTol=1e-10);
        end

        function rejectsUnsupportedProblemsWithoutChangingPairedSolves(testCase)
            grid = IMVerticalGrid.physicalDepth([-100 0],33);
            space = IMGalerkinSpace(grid,ones(size(grid.z)));
            bg = IMBackground.constantStratification(zDomain=grid.zDomain,surfaceCondition="freeSurface");
            rigid = IMBackground.constantStratification(zDomain=grid.zDomain,surfaceCondition="rigidLid");
            other = IMBackground.constantStratification(zDomain=[-120 0],surfaceCondition="freeSurface");
            equator = IMBackground.constantStratification(zDomain=grid.zDomain,surfaceCondition="freeSurface",latitude=0);
            wave = @(b,k) IMInternalModes.waveModesAtWavenumber(b,k=k);
            pv = @(b,g0,gd) IMInternalModes.geostrophicAPVModes(b,g0=g0,gd=gd);
            testCase.verifyError(@() space.solveEVP(wave(rigid,1)),"IMGalerkinSpace:UnsupportedBoundary");
            testCase.verifyError(@() space.solveEVP(wave(other,1)),"IMGalerkinSpace:DomainMismatch");
            testCase.verifyError(@() space.solveEVP(wave(equator,1)),"IMGalerkinSpace:ZeroCoriolis");
            testCase.verifyError(@() space.solveEVP(wave(bg,0)),"IMGalerkinSpace:InvalidWavenumber");
            testCase.verifyError(@() space.solveEVP(pv(bg,0,Inf)),"IMGalerkinSpace:UnsupportedBoundary");
            testCase.verifyError(@() space.solveEVP(pv(bg,Inf,1)),"IMGalerkinSpace:UnsupportedBoundary");
            testCase.verifyError(@() space.solveEVP(pv(rigid,Inf,Inf)),"IMGalerkinSpace:UnsupportedBoundary");
            bottom = IMGeostrophicZeroAPVModes.atWavenumber(bg,0.01,endpoints="bottom");
            multiple = IMGeostrophicZeroAPVModes.atWavenumber(bg,[1 2],endpoints="surface");
            testCase.verifyError(@() space.solveGeostrophicZeroAPVModes(bottom),"IMGalerkinSpace:UnsupportedBoundary");
            testCase.verifyError(@() space.solveGeostrophicZeroAPVModes(multiple),"IMGalerkinSpace:InvalidWavenumber");
            neutral = IMBackground(N2=@(z) 1e-4*max(-z/100-0.1,0).^2,zDomain=grid.zDomain,surfaceCondition="freeSurface");
            evp = pv(neutral,Inf,Inf);
            testCase.verifyError(@() space.solveEVP(evp),"IMGalerkinSpace:InvalidStratification");
            paired = IMSolverSpectral(grid=grid).solveEVP(evp,nModes=2);
            testCase.verifyTrue(all(isfinite(paired.G(grid.z)),"all"));
        end
    end
end
