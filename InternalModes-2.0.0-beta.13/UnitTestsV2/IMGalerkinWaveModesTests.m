classdef IMGalerkinWaveModesTests < matlab.unittest.TestCase
    % Check the weak wave problem against independent integrals and free modes.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function signedDepthsSurviveRoundingToTheInertialFrequency(testCase)
            background = IMBackground.constantStratification(N0=0.5,zDomain=[-6 0], ...
                rotationRate=0.5,latitude=-90,g=2,surfaceCondition="freeSurface");
            grid = IMVerticalGrid.physicalDepth(background.zDomain,17);
            D = grid.D;
            x = (grid.z-grid.z(1))/D;
            space = IMGalerkinSpace(grid,[ones(size(x)),1-2*x]);

            % The original primitives x and x(1-x) have this exact Gram
            % matrix. Only the first contributes to the free-surface term.
            T = [1/3 1/12;1/12 1/30];
            A = D^2*(0.5^2-background.f0^2)/background.g*T + D*diag([1 0]);
            for k = [0.3 1e-12]
                B = diag([1 1/3])+(k*D)^2*T;
                waves = space.solveEVP(IMInternalModes.waveModesAtWavenumber(background,k=k));
                C = space.changeOfBasis\waves.coefficients;
                testCase.verifyClass(waves,"IMGalerkinWaveModes");
                testCase.verifyEqual(waves.nColumns,2);
                testCase.verifyEqual(waves.normalization,"waveEnergy");
                testCase.verifyEqual(waves.modeInfo.branch,["surface";"subinertial"]);
                testCase.verifyEqual(waves.h,sort(eig(A,B),"descend").',AbsTol=1e-12);
                testCase.verifyEqual(waves.eigenvalues,1./waves.h,RelTol=1e-13);
                testCase.verifyEqual(A*C,(B*C).*waves.h,AbsTol=2e-12);
                testCase.verifyEqual(C'*B*C,eye(2),AbsTol=1e-13);
                testCase.verifyLessThan(max(waves.diagnostics.weakResidual),1e-12);
                testCase.verifyEqual(waves.frequency,sqrt(background.f0^2+background.g*k^2*waves.h),AbsTol=1e-14);
                if k == 1e-12
                    testCase.verifyEqual(waves.frequency,abs(background.f0)*ones(1,2));
                end
            end
        end

        function analyticalWaveSpanRecoversEachFreeMode(testCase)
            background = IMBackground.constantStratification(N0=0.01,zDomain=[-1000 0],surfaceCondition="freeSurface");
            evp = IMInternalModes.waveModesAtWavenumber(background,k=2e-4);
            exact = IMSolverAnalytical().solveEVP(evp,nModes=5);
            grid = IMVerticalGrid.physicalDepth(background.zDomain,65);
            space = IMGalerkinSpace(grid,exact.F(grid.z));
            waves = space.solveEVP(evp);
            z = linspace(-1000,0,111).';
            testCase.verifyEqual(waves.modeInfo.branch,exact.modeInfo.branch);
            testCase.verifyEqual(waves.h,exact.h,RelTol=2e-10);
            testCase.verifyEqual(waves.F(z),exact.F(z),AbsTol=2e-9);
            testCase.verifyEqual(waves.G(z),exact.G(z),AbsTol=2e-10);
            testCase.verifyEqual(waves.Fz(z),exact.Fz(z),AbsTol=2e-11);
            testCase.verifyEqual(waves.boundaryTraces.F,waves.F(z([1 end])),AbsTol=1e-13);
            testCase.verifyEqual(waves.boundaryTraces.G,waves.G(z([1 end])),AbsTol=1e-13);
        end

        function complexCoordinatesPreserveModesOnTheSuppliedQuadrature(testCase)
            source = IMVerticalGrid.physicalDepth([-12 0],25);
            w = source.weights;
            w([2 11]) = w([11 2]);
            grid = IMVerticalGrid(z=source.z,weights=w,calculus=source.calculus);
            background = IMBackground(N2=@(z) 0.2+0.01*z,zDomain=grid.zDomain,surfaceCondition="freeSurface");
            k = 0.12;
            evp = IMInternalModes.waveModesAtWavenumber(background,k=k);
            x = (grid.z-grid.z(1))/grid.D;
            X = [ones(size(x)),x,x.^2];
            original = IMGalerkinSpace(grid,X);
            mixed = IMGalerkinSpace(grid,X*[1 1i 0;-2i 0 1;0 1 1i]);
            a = original.solveEVP(evp);
            b = mixed.solveEVP(evp);
            m = w/grid.D;
            overlap = a.F(grid.z)'*(m.*b.F(grid.z))+(k*grid.D)^2*a.G(grid.z)'*(m.*b.G(grid.z));
            testCase.verifyEqual(b.h,a.h,RelTol=1e-10);
            testCase.verifyEqual(abs(overlap),eye(3),AbsTol=1e-11);
        end

        function fullPrimitiveRetainsTheHighestChebyshevTerm(testCase)
            background = IMBackground.constantStratification(N0=0.01,zDomain=[-2 0],surfaceCondition="freeSurface");
            grid = IMVerticalGrid.physicalDepth(background.zDomain,9);
            space = IMGalerkinSpace(grid,(-1).^(0:8).');
            waves = space.solveEVP(IMInternalModes.waveModesAtWavenumber(background,k=0.1));
            % Integrate T8(z+1)/2 analytically and evaluate between nodes.
            z = linspace(-2,0,57).';
            theta = acos(z+1);
            Q = (cos(9*theta)+1)/36-(cos(7*theta)+1)/28;
            c = space.changeOfBasis\waves.coefficients;
            testCase.verifyEqual(waves.G(z),Q*c,AbsTol=1e-13);
            testCase.verifyEqual(grid.D*waves.Gz(z),cos(8*theta)*c,AbsTol=1e-12);
            testCase.verifyEqual(waves.F(grid.z),grid.D*waves.Gz(grid.z),AbsTol=1e-12);
            testCase.verifyEqual(waves.boundaryTraces.G(1,:),0,AbsTol=1e-14);
        end
    end
end
