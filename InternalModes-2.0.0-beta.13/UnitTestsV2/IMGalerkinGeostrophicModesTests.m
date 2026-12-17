classdef IMGalerkinGeostrophicModesTests < matlab.unittest.TestCase
    % Check the weak PV equation and unit boundary response against polynomials.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function linearProfilesSeparateInteriorShearFromBoundaryValues(testCase)
            grid = IMVerticalGrid.physicalDepth([-1200 -200],17);
            D = grid.D;
            x = (grid.z-grid.z(1))/D;
            N2 = @(z) 0.01./(1+(z-grid.z(1))/D);
            bg = IMBackground(N2=N2,zDomain=grid.zDomain,surfaceCondition="freeSurface");
            space = IMGalerkinSpace(grid,[ones(size(x)),x]);
            % Exact integrals in the original basis [1,x], with 1/N^2 linear.
            M = [1 1/2;1/2 1/3];
            H = (1.5*bg.g/(0.01*D^2))*[0 0;0 1];
            z = [grid.z(1);-903;-586;grid.z(end)];
            for g0 = [Inf bg.g -bg.g/2]
                evp = IMInternalModes.geostrophicAPVModes(bg,g0=g0,gd=Inf);
                pv = space.solveEVP(evp);
                testCase.verifyClass(pv,"IMGalerkinGeostrophicModes");
                testCase.verifyEqual(pv.nColumns,2);
                testCase.verifyEqual(pv.normalization,"rmsF");
                C = space.changeOfBasis\pv.coefficients;
                r = pv.inverseDepth;
                A = H+(1+bg.g/g0)*ones(2)/D;
                testCase.verifyEqual(C'*M*C,eye(2),AbsTol=2e-12);
                testCase.verifyEqual(A*C,(M*C).*r,AbsTol=2e-14);
                testCase.verifyEqual(pv.eigenvalues,r);
                testCase.verifyEqual(pv.h,1./r,RelTol=2e-13);
                testCase.verifyEqual(nnz(r<0),double(g0<0));
                testCase.verifyLessThan(max(pv.diagnostics.weakResidual),2e-11);

                F = [ones(size(z)),(z-grid.z(1))/D]*C;
                Fz = ones(size(z))*C(2,:)/D;
                G = -bg.g*Fz./N2(z);
                testCase.verifyEqual(pv.F(z),F,AbsTol=2e-12);
                testCase.verifyEqual(pv.Fz(z),Fz,AbsTol=2e-14);
                testCase.verifyEqual(pv.GInterior(z),G,AbsTol=2e-11);
                G(1,:) = 0;
                G(end,:) = (1+bg.g/g0)*F(end,:);
                testCase.verifyEqual(pv.G(z),G,AbsTol=2e-11);
                testCase.verifyEqual(pv.boundaryTraces.F,F([1 end],:),AbsTol=2e-12);
                testCase.verifyEqual(pv.boundaryTraces.G,G([1 end],:),AbsTol=2e-12);
                testCase.verifyEqual(pv.boundaryTraces.B,[0 0;bg.g/g0*F(end,:)],AbsTol=2e-12);
            end
        end

        function prescribedPVAndBoundaryBuoyancyDetermineTheSameFlow(testCase)
            bg = IMBackground.constantStratification(N0=0.05,zDomain=[-1000 0],surfaceCondition="freeSurface");
            grid = IMVerticalGrid.physicalDepth(bg.zDomain,21);
            z = grid.z;
            x = (z-z(1))/grid.D;
            X = [ones(size(x)),x,x.^2];
            k = 2*abs(bg.f0)/sqrt(bg.g*grid.D);
            shear = bg.f0^2/(grid.D^2*bg.N2(0));
            surface = bg.f0^2/(bg.g*grid.D);
            % For phi = 1+a*x^2 the bottom displacement vanishes. Choose
            % the first curvature for B=0 and prescribe a nonzero second B.
            scale = 1+2*bg.g/(grid.D*bg.N2(0));
            a = [-1/scale 0.2];
            phi = 1+x.^2*a;
            q = -k^2*phi+2*shear*a;
            B = [0 -1-scale*a(2)];
            % Direct physical inversions in [1,x,x^2] with exact moments.
            A = k^2*hilb(3)+shear*[0 0 0;0 1 1;0 1 4/3]+surface*ones(3);
            Fbb = -X*(A\(surface*ones(3,1)));
            qCoefficients = [-k^2+2*shear*a;zeros(1,2);-k^2*a];
            direct = -X*(A\(hilb(3)*qCoefficients+surface*ones(3,1)*B));
            testCase.verifyEqual(direct,phi,AbsTol=2e-12);
            problem = IMGeostrophicZeroAPVModes.atWavenumber(bg,k,endpoints="surface");
            for mixing = {eye(3),[1 1i 0;0 1 1i;1i 0 1]}
                space = IMGalerkinSpace(grid,X*mixing{1});
                bb = space.solveGeostrophicZeroAPVModes(problem);
                testCase.verifyEqual(bb.normalization,"endpointResponse");
                testCase.verifyEmpty(bb.eigenvalues);
                testCase.verifyEqual(bb.F(z),Fbb,AbsTol=2e-12);
                testCase.verifyEqual(bb.boundaryTraces.B,[0;1],AbsTol=2e-12);
                testCase.verifyEqual(bb.G(z([1 end])),[0;1+Fbb(end)],AbsTol=2e-12);
                testCase.verifyLessThan(max(bb.diagnostics.weakResidual),2e-11);
                for g0 = [Inf -bg.g -bg.g/2]
                    pv = space.solveEVP(IMInternalModes.geostrophicAPVModes(bg,g0=g0,gd=Inf));
                    mu = pv.inversionFactors(k);
                    F = pv.F(z);
                    if g0 == -bg.g
                        j = find(pv.inverseDepth==0);
                        testCase.assertNumElements(j,1);
                        testCase.verifyEqual(pv.h(j),Inf);
                        testCase.verifyEqual(mu(j),k^2);
                        testCase.verifyEqual(F(:,j),F(1,j)*ones(size(z)),AbsTol=2e-12);
                    end
                    amplitudes = -(F'*(grid.weights.*q)/grid.D)./mu.';
                    boundaryAmplitude = B-pv.boundaryTraces.B(2,:)*amplitudes;
                    reconstructed = F*amplitudes+bb.F(z)*boundaryAmplitude;
                    testCase.verifyEqual(reconstructed,direct,AbsTol=2e-11);
                end
            end
        end

        function singularModalInversionLeavesTheBoundaryResponseWellDefined(testCase)
            bg = IMBackground.constantStratification(zDomain=[-500 0],surfaceCondition="freeSurface");
            grid = IMVerticalGrid.physicalDepth(bg.zDomain,17);
            space = IMGalerkinSpace(grid,ones(size(grid.z)));
            pv = space.solveEVP(IMInternalModes.geostrophicAPVModes(bg,g0=-bg.g/2,gd=Inf));
            k = abs(bg.f0)/sqrt(bg.g*grid.D);
            testCase.verifyEqual(pv.inverseDepth,-1/grid.D,RelTol=2e-13);
            testCase.verifyEqual(pv.inversionFactors(k/2),-3*k^2/4,RelTol=2e-13);
            testCase.verifyError(@() pv.inversionFactors(k),"IMGalerkinGeostrophicModes:NearSingularMu");
            bb = space.solveGeostrophicZeroAPVModes(IMGeostrophicZeroAPVModes.atWavenumber(bg,k,endpoints="surface"));
            testCase.verifyEqual(bb.F(grid.z),-0.5*ones(size(grid.z)),AbsTol=2e-13);
        end

        function surfaceResponseAgreesWithTheAnalyticalZeroAPVSolver(testCase)
            bg = IMBackground.constantStratification(N0=0.01,zDomain=[-1000 0],surfaceCondition="freeSurface");
            problem = IMGeostrophicZeroAPVModes.atWavenumber(bg,2e-5,endpoints="surface");
            exact = IMSolverAnalytical().solveGeostrophicZeroAPVModes(problem);
            grid = IMVerticalGrid.physicalDepth(bg.zDomain,49);
            space = IMGalerkinSpace(grid,[ones(size(grid.z)),exact.F(grid.z)]);
            bb = space.solveGeostrophicZeroAPVModes(problem);
            z = linspace(-1000,0,75).';
            testCase.verifyEqual(bb.F(z),exact.F(z),AbsTol=1e-12);
            testCase.verifyEqual(bb.G(z),exact.G(z),AbsTol=2e-10);
            testCase.verifyError(@() bb.inversionFactors(problem.k),"IMGalerkinGeostrophicModes:NoPV");
        end

        function unitResponseDoesNotRequireAConstant(testCase)
            bg = IMBackground.constantStratification(zDomain=[-500 0],surfaceCondition="freeSurface");
            grid = IMVerticalGrid.physicalDepth(bg.zDomain,17);
            x = (grid.z-grid.z(1))/grid.D;
            space = IMGalerkinSpace(grid,x);
            k = 1e-5;
            problem = IMGeostrophicZeroAPVModes.atWavenumber(bg,k,endpoints="surface");
            bb = space.solveGeostrophicZeroAPVModes(problem);
            surface = bg.f0^2/(bg.g*grid.D);
            factor = -surface/(k^2/3+bg.f0^2/(bg.N2(0)*grid.D^2)+surface);
            testCase.verifyEqual(bb.F(grid.z),factor*x,AbsTol=2e-13);
        end
    end
end
