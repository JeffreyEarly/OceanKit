classdef IMCompositeGalerkinSolverTests < matlab.unittest.TestCase
    % Test the weak solvers and column budgets on continuous trial spaces.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function wavesKeepBothDepthSignsAtNearInertialFrequencies(testCase)
            D = 1000;
            rotationRate = 7.2921e-5;
            latitude = 33;
            f = 2*rotationRate*sind(latitude);
            N2 = @(z) f^2*(1/4+12*(z/D).^2);
            bg = IMBackground(N2=N2,zDomain=[-D 0],rotationRate=rotationRate,latitude=latitude,surfaceCondition="freeSurface");
            space = IMGalerkinSpace.piecewiseChebyshev(bg,degree=[8 4],quadraturePoints=[65 33]);
            testCase.verifyEqual(space.grid.interfaces,-250,AbsTol=1e-9);
            z = space.grid.z;
            m = space.grid.weights/D;
            for k = [1e-16 1e-4 1e-3]
                waves = space.solveEVP(IMInternalModes.waveModesAtWavenumber(bg,k=k));
                testCase.verifyEqual(waves.nColumns,space.nModes);
                testCase.verifyEqual(waves.normalization,"waveEnergy");
                branches = waves.modeInfo.branch;
                testCase.verifyEqual(unique(branches),["internal";"subinertial";"surface"]);
                testCase.verifyEqual(branches == "subinertial",waves.h(:) < 0);
                testCase.verifyTrue(all(waves.diagnostics.depthSignResolved));
                if k == 1e-16
                    testCase.verifyEqual(waves.frequency,abs(f)*ones(size(waves.h)));
                end

                F = waves.F(z);
                G = waves.G(z);
                gram = F'*(m.*F)+(k*D)^2*G'*(m.*G);
                restoring = (D^2/bg.g)*G'*((m.*(N2(z)-f^2)).*G)+D*G(end,:)'*G(end,:);
                testCase.verifyEqual(gram,eye(space.nModes),AbsTol=2e-12);
                testCase.verifyEqual(restoring,diag(waves.h),AbsTol=2e-11);
                testCase.verifyLessThan(max(waves.diagnostics.weakResidual),1e-12);
            end
        end

        function zeroDepthDirectionsRemainUnresolved(testCase)
            grid = twoElements([-2 -1 0]);
            bg = IMBackground.constantStratification(N0=1,rotationRate=0.5,latitude=90,zDomain=grid.zDomain,surfaceCondition="freeSurface");
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[2 2]);
            waves = space.solveEVP(IMInternalModes.waveModesAtWavenumber(bg,k=1));
            % At N = |f| the free-surface term alone has rank one.
            testCase.verifyEqual(waves.nColumns,space.nModes);
            testCase.verifyEqual(nnz(waves.modeInfo.branch == "zeroDepth"),space.nModes-1);
            testCase.verifyEqual(waves.diagnostics.depthSignResolved,waves.h ~= 0);
        end

        function pvAndUnitResponseRecoverIndependentHatInversion(testCase)
            grid = twoElements([-1000 -500 0]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[1 1]);
            bg = IMBackground.constantStratification(N0=0.05,zDomain=grid.zDomain,surfaceCondition="freeSurface");
            % Exact depth-mean mass and shear forms for the three vertex hats.
            t = 2*(grid.z+500)/grid.D;
            X = [max(-t,0),1-abs(t),max(t,0)];
            M = [2 1 0;1 4 1;0 1 2]/12;
            S = 2*[1 -1 0;-1 2 -1;0 -1 1]/grid.D^2;
            beta = bg.f0^2/(bg.g*grid.D);
            s = [0;0;1];
            q = beta*[1 0;2 -1;-1 3];
            B = [0 1];
            g0 = [Inf -bg.g -bg.g/2];
            pv = cell(size(g0));
            for j = 1:numel(g0)
                pv{j} = space.solveEVP(IMInternalModes.geostrophicAPVModes(bg,g0=g0(j),gd=Inf));
                F = pv{j}.F(grid.z);
                testCase.verifyEqual(pv{j}.normalization,"rmsF");
                testCase.verifyEqual(F'*(grid.weights.*F)/grid.D,eye(3),AbsTol=1e-12);
                testCase.verifyLessThan(max(pv{j}.diagnostics.weakResidual),1e-12);
            end

            for k = sqrt(beta)*[2 5]
                A = k^2*M+(bg.f0^2/bg.N2(0))*S+beta*(s*s');
                direct = -X*(A\(M*q+beta*s*B));
                bb = space.solveGeostrophicZeroAPVModes(IMGeostrophicZeroAPVModes.atWavenumber(bg,k,endpoints="surface"));
                testCase.verifyEqual(bb.F(grid.z),-X*(A\(beta*s)),AbsTol=1e-12);
                testCase.verifyEqual(bb.boundaryTraces.B,[0;1]);
                testCase.verifyLessThan(bb.diagnostics.weakResidual,1e-12);
                for j = 1:numel(g0)
                    mu = pv{j}.inversionFactors(k);
                    F = pv{j}.F(grid.z);
                    if g0(j) == -bg.g
                        constant = find(pv{j}.inverseDepth == 0);
                        testCase.assertNumElements(constant,1);
                        testCase.verifyEqual(mu(constant),k^2);
                        testCase.verifyEqual(F(:,constant),F(1,constant)*ones(size(t)),AbsTol=1e-12);
                    end
                    a = -(pv{j}.coefficients'*space.project(X*q))./mu.';
                    ab = B-pv{j}.boundaryTraces.B(2,:)*a;
                    testCase.verifyEqual(F*a+bb.F(grid.z)*ab,direct,AbsTol=2e-12);
                end
            end
            negative = pv{3}.inverseDepth(pv{3}.inverseDepth < 0);
            testCase.assertNumElements(negative,1);
            kSingular = sqrt(-bg.f0^2*negative/bg.g);
            testCase.verifyError(@() pv{3}.inversionFactors(kSingular),"IMGalerkinGeostrophicModes:NearSingularMu");
        end

        function matchedFluxCancelsAndClosedBoundariesDissipate(testCase)
            grid = twoElements([-8 -4 -2]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[3 2]);
            t = grid.z+4;
            a = space.project(t+2*max(t,0));
            shear = space.Pz*a;
            K = ones(size(t));
            K(grid.elementRows{1}) = 3;
            J = K.*shear;
            testCase.verifyEqual(J,3*ones(size(t)),AbsTol=1e-11);
            matched = space.projectFluxDivergence(J,surfaceFlux=3,bottomFlux=3);
            testCase.verifyEqual(matched,zeros(space.nModes,1),AbsTol=1e-11);
            closed = space.projectFluxDivergence(J,surfaceFlux=0,bottomFlux=0);
            testCase.verifyEqual(closed(1),0);
            testCase.verifyEqual(a'*closed,-grid.integrate(K.*abs(shear).^2)/grid.D,AbsTol=1e-12);
            testCase.verifyLessThan(real(a'*closed),0);
        end

        function compositeGridsKeepSolverRestrictions(testCase)
            grid = twoElements([-8 -4 0]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[2 2]);
            bg = IMBackground.constantStratification(zDomain=grid.zDomain,surfaceCondition="freeSurface");
            wave = IMInternalModes.waveModesAtWavenumber(bg,k=0);
            pv = IMInternalModes.geostrophicAPVModes(bg,g0=Inf,gd=1);
            bb = IMGeostrophicZeroAPVModes.atWavenumber(bg,0.1,endpoints="bottom");
            testCase.verifyError(@() space.solveEVP(wave),"IMGalerkinSpace:InvalidWavenumber");
            testCase.verifyError(@() space.solveEVP(pv),"IMGalerkinSpace:UnsupportedBoundary");
            testCase.verifyError(@() space.solveGeostrophicZeroAPVModes(bb),"IMGalerkinSpace:UnsupportedBoundary");
            for N2 = {@(z) (z+4).^2,@(z) max(-4-z,0),@(z) NaN(size(z))}
                invalid = IMBackground(N2=N2{1},zDomain=grid.zDomain,surfaceCondition="freeSurface");
                evp = IMInternalModes.waveModesAtWavenumber(invalid,k=0.1);
                testCase.verifyError(@() space.solveEVP(evp),"IMGalerkinSpace:InvalidStratification");
            end
        end
    end
end

function grid = twoElements(edges)
lower = IMVerticalGrid.physicalDepth(edges(1:2),9);
upper = IMVerticalGrid.physicalDepth(edges(2:3),7);
grid = IMCompositeVerticalGrid([lower upper]);
end
