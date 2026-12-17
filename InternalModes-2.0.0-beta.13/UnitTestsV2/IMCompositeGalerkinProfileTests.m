classdef IMCompositeGalerkinProfileTests < matlab.unittest.TestCase
    % Check physical traces separately from residuals of the assembled forms.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function jumpPointConventionDoesNotAffectAnyWeakForm(testCase)
            grid = IMCompositeVerticalGrid([IMVerticalGrid.physicalDepth([-2 -1],5) IMVerticalGrid.physicalDepth([-1 0],5)]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[1 1]);
            k = 0.5;
            % Within the elements N^2 is 1 below and 4 above, regardless of
            % which number the background assigns at the shared depth.
            N2 = [ones(5,1);4*ones(5,1)];
            m = grid.weights/grid.D;
            for point = [1 4]
                bg = makeBackground(@(z) 1+3*(z > -1)+(point-1)*(z == -1),grid);
                [waves,pv,bb] = solveAll(space,bg,k);

                % For F = z and g0 = -g only the depth mean of 1/N^2 remains.
                a = pv.coefficients'*space.project(grid.z);
                testCase.verifyEqual(sum(abs(a).^2.*pv.inverseDepth.')/bg.g,5/8,AbsTol=1e-13);

                G = waves.G(grid.z);
                restoring = grid.D^2/bg.g*G'*((m.*(N2-bg.f0^2)).*G)+grid.D*G(end,:)'*G(end,:);
                testCase.verifyEqual(restoring,diag(waves.h),AbsTol=1e-12);

                beta = bg.f0^2/(bg.g*grid.D);
                s = space.P(end,:);
                A = k^2*eye(3)+bg.f0^2*space.Pz'*((m./N2).*space.Pz)+beta*(s'*s);
                testCase.verifyEqual(A*bb.coefficients,-beta*s',AbsTol=1e-13);

                % GInterior uses the same side for both shear and N^2.
                for modes = {pv,bb}
                    solution = modes{1};
                    interior = -bg.g*solution.Fz(grid.z)./N2;
                    testCase.verifyEqual(solution.GInterior(grid.z),interior,AbsTol=1e-12);
                    testCase.verifyEqual(solution.GInterior(-1,side="lower"),interior(5,:),AbsTol=1e-12);
                    testCase.verifyEqual(solution.GInterior(-1,side="upper"),interior(6,:),AbsTol=1e-12);
                    physical = interior;
                    physical([1 end],:) = solution.boundaryTraces.G;
                    testCase.verifyEqual(solution.G(grid.z),physical,AbsTol=1e-12);
                    testCase.verifyEqual(solution.G([-1;0;-2],side="upper"),physical([6 10 1],:),AbsTol=1e-12);
                end
            end
        end

        function sharedValuesAndTwoSlopesSurviveModalRotation(testCase)
            grid = IMCompositeVerticalGrid([IMVerticalGrid.physicalDepth([-2 -1],7) IMVerticalGrid.physicalDepth([-1 0],5)]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[1 1]);
            bg = makeBackground(@(z) 2+z/2,grid);
            [waves,pv,bb] = solveAll(space,bg,0.1);
            ambiguous = "IMCompositeLobattoCalculus:AmbiguousInterface";
            for modes = {waves,pv,bb}
                solution = modes{1};
                F = solution.F(grid.z);
                vertices = F([1 7 end],:);
                slopes = diff(vertices);
                testCase.verifyEqual(F(7,:),F(8,:));
                testCase.verifyEqual(solution.F([-1;-2;0]),vertices([2 1 3],:),AbsTol=1e-13);
                testCase.verifyEqual(solution.Fz(grid.z),slopes([ones(1,7) 2*ones(1,5)],:),AbsTol=1e-12);
                testCase.verifyEqual(solution.Fz([-1;-0.25;-1.5],side="lower"),slopes([1 2 1],:),AbsTol=1e-12);
                testCase.verifyEqual(solution.Fz(-1,side="upper"),slopes(2,:),AbsTol=1e-12);
                testCase.verifyError(@() solution.Fz(-1),ambiguous);
            end
            testCase.verifyError(@() pv.GInterior(-1),ambiguous);
            testCase.verifyError(@() bb.G(-1),ambiguous);
            testCase.verifyEqual(waves.G(-1),(waves.F(-2)+waves.F(-1))/(2*grid.D),AbsTol=1e-13);
            testCase.verifyEqual(grid.D*waves.Gz(-1),waves.F(-1),AbsTol=1e-13);
            testCase.verifyEqual(grid.D*waves.Gz(grid.z),waves.F(grid.z),AbsTol=1e-13);
            testCase.verifyEqual(waves.G([-2;0]),waves.boundaryTraces.G,AbsTol=1e-13);
        end

        function derivativesFollowFullMappedPolynomials(testCase)
            lower = IMVerticalGrid.fromMetric(chebfun(@(z) exp(z+2),[-4 -2]),6);
            upper = IMVerticalGrid.fromMetric(chebfun(@(z) 1+z.^2,[-2 0]),5);
            grid = IMCompositeVerticalGrid([lower upper]);
            % Saturate both elements so interpolating the sampled primitive
            % would alias its highest Chebyshev term.
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[5 4]);
            bg = makeBackground(@(z) 2+z/4,grid);
            [waves,pv,bb] = solveAll(space,bg,0.25);
            z = [-0.4;-3.2;-1.7;-2.1];
            dz = 1e-6;
            for modes = {waves,pv,bb}
                solution = modes{1};
                expected = (solution.F(z+dz)-solution.F(z-dz))/(2*dz);
                testCase.verifyEqual(solution.Fz(z),expected,AbsTol=1e-7);
            end
            testCase.verifyEqual(waves.Gz(z),(waves.G(z+dz)-waves.G(z-dz))/(2*dz),AbsTol=1e-8);
            testCase.verifyGreaterThan(norm(grid.D*waves.Gz(z)-waves.F(z)),1e-3);
            testCase.verifyEqual(pv.GInterior(z),-bg.g*pv.Fz(z)./bg.N2(z),AbsTol=1e-12);
            testCase.verifyEqual(bb.G(z),-bg.g*bb.Fz(z)./bg.N2(z),AbsTol=1e-12);
        end

        function severalJumpsKeepTheirOwnPhysicalLimits(testCase)
            bg = IMBackground(N2=@(z) 1+2*(z >= -2)+4*(z > -1),zDomain=[-3 0],surfaceCondition="freeSurface");
            grid = IMCompositeVerticalGrid.bandwidth(bg,interfaces=[-2 -1],nPoints=[7 5 9],breakpoints=[-2 -1],smoothingLength=0.5);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[2 2 2]);
            pv = space.solveEVP(IMInternalModes.geostrophicAPVModes(bg,g0=-bg.g,gd=Inf));
            expected = -bg.g*pv.Fz(grid.z)./[ones(7,1);3*ones(5,1);7*ones(9,1)];
            testCase.verifyEqual(pv.GInterior(grid.z),expected,AbsTol=1e-11);
            testCase.verifyEqual(pv.G([-1;-2;-1],side="lower"),expected([12 7 12],:),AbsTol=1e-11);
            testCase.verifyEqual(pv.G([-1;-2;-1],side="upper"),expected([13 8 13],:),AbsTol=1e-11);
        end

        function roundedDepthSelectsBothLimitsWithoutMergingNodes(testCase)
            % A computed crossing and the requested depth can differ by
            % several ulps measured on the scale of the whole column.
            zI = -50-2*eps(4000);
            grid = IMCompositeVerticalGrid([IMVerticalGrid.physicalDepth([-4000 zI],9) IMVerticalGrid.physicalDepth([zI 0],7)]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[2 2]);
            bg = makeBackground(@(z) 1+3*(z > zI),grid);
            [waves,pv,bb] = solveAll(space,bg,1e-4);
            testCase.verifyEqual(waves.F(-50),waves.F(zI));
            testCase.verifyEqual(waves.G(-50),waves.G(zI));
            testCase.verifyEqual(waves.Gz(-50),waves.Gz(zI));
            testCase.verifyError(@() waves.Fz(-50),"IMCompositeLobattoCalculus:AmbiguousInterface");
            for side = ["lower","upper"]
                testCase.verifyEqual(waves.Fz(-50,side=side),waves.Fz(zI,side=side));
                testCase.verifyEqual(pv.GInterior(-50,side=side),pv.GInterior(zI,side=side));
                testCase.verifyEqual(bb.G(-50,side=side),bb.G(zI,side=side));
            end
            neighbor = grid.z([8 11]);
            testCase.verifyEqual(waves.Fz(neighbor,side="lower"),waves.Fz(neighbor,side="upper"));
            testCase.verifyGreaterThan(norm(waves.Fz(-50,side="upper")-waves.Fz(-50,side="lower")),1e-3);
        end
    end
end

function bg = makeBackground(N2,grid)
bg = IMBackground(N2=N2,zDomain=grid.zDomain,rotationRate=0.75,latitude=90,surfaceCondition="freeSurface");
end

function [waves,pv,bb] = solveAll(space,bg,k)
waves = space.solveEVP(IMInternalModes.waveModesAtWavenumber(bg,k=k));
pv = space.solveEVP(IMInternalModes.geostrophicAPVModes(bg,g0=-bg.g,gd=Inf));
bb = space.solveGeostrophicZeroAPVModes(IMGeostrophicZeroAPVModes.atWavenumber(bg,k,endpoints="surface"));
end
