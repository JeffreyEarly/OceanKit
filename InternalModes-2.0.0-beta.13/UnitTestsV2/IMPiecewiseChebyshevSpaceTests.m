classdef IMPiecewiseChebyshevSpaceTests < matlab.unittest.TestCase
    % Check continuous trial spaces independently of any modal eigenproblem.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function automaticSurfaceLayerMatchesExplicitSpace(testCase)
            background = makeBackground(@(z) 1/4+12*(z/1000).^2,[-1000 0]);
            space = IMGalerkinSpace.piecewiseChebyshev(background);
            explicit = IMGalerkinSpace.piecewiseChebyshev(background,interfaces=-250,degree=[136 20],quadraturePoints=[1536 512],smoothingLength=0);
            grid = space.grid;
            info = space.diagnostics;
            testCase.verifyEqual(info.interfaces,-250,AbsTol=1e-9);
            testCase.verifyEqual(info.degree,[136 20]);
            testCase.verifyEqual(info.quadraturePoints,[1536 512]);
            testCase.verifyEqual(info.smoothingLength,0);
            testCase.verifyEqual(space.nModes,157);
            testCase.verifyEqual(info.rank,157);
            testCase.verifyEqual(grid.z,explicit.grid.z,AbsTol=1e-9);
            testCase.verifyEqual(grid.weights,explicit.grid.weights,AbsTol=1e-11);
            % Compare the spans without assuming a particular QR orientation.
            overlap = explicit.project(space.P);
            testCase.verifyEqual(overlap'*overlap,eye(157),AbsTol=1e-11);
            testCase.verifyEqual(space.P'*(grid.weights.*space.P)/grid.D,eye(157),AbsTol=1e-12);
            testCase.verifyEqual(space.P(1536,:),space.P(1537,:));
            testCase.verifyEqual(space.Q(1536,:),space.Q(1537,:));
            testCase.verifyEqual(space.P(:,1),ones(grid.nPoints,1),AbsTol=1e-13);
            testCase.verifyEqual(space.Pz(:,1),zeros(grid.nPoints,1));
        end

        function linearElementsRetainBothSlopesAndColumnBudget(testCase)
            grid = IMCompositeVerticalGrid([IMVerticalGrid.physicalDepth([-8 -4],9) IMVerticalGrid.physicalDepth([-4 -2],7)]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[1 1]);
            testCase.verifyEqual(space.nModes,3);
            t = grid.z+4;
            F = t+2*max(t,0);
            a = space.project(F);
            testCase.verifyEqual(space.reconstruct(a),F,AbsTol=1e-13);
            testCase.verifyEqual(space.Pz*a,[ones(9,1);3*ones(7,1)],AbsTol=1e-12);
            testCase.verifyEqual(grid.D*space.Q*a,t.^2/2+max(t,0).^2-8,AbsTol=1e-12);
            testCase.verifyEqual(grid.D*space.primitive.differentiate(),space.P,AbsTol=1e-13);

            % Flux samples can have two traces even when the tests are continuous.
            J = [1+(1:9).';(1:7).']*[1 2i];
            Js = [3 -2i];
            Jb = [5i 7];
            b = space.projectFluxDivergence(J,surfaceFlux=Js,bottomFlux=Jb);
            testCase.verifyEqual(b(1,:),(Js-Jb)/grid.D,AbsTol=1e-13);
        end

        function mappedSpaceSpansEveryLocalPolynomial(testCase)
            lower = IMVerticalGrid.fromMetric(chebfun(@(z) 1+(z+4)/2,[-4 -2]),13);
            upper = IMVerticalGrid.physicalDepth([-2 0],9);
            grid = IMCompositeVerticalGrid([lower upper]);
            space = IMGalerkinSpace.piecewiseChebyshev(grid,degree=[5 3]);
            testCase.verifyEqual(space.grid.z,grid.z);
            testCase.verifyEqual(space.grid.weights,grid.weights);
            testCase.verifyEqual(space.nModes,9);
            % Independent continuous basis. Each native coordinate vanishes at the join.
            y = lower.z+4;
            x = (y+y.^2/4)/3-1;
            u = (upper.z+2)/2;
            profiles = [ones(grid.nPoints,1),blkdiag(x.^(1:5),u.^(1:3))];
            testCase.verifyEqual(space.reconstruct(space.project(profiles)),profiles,AbsTol=1e-12);
            singleGrid = IMGalerkinSpace.piecewiseChebyshev(lower,degree=5);
            testCase.verifyClass(singleGrid.grid,"IMVerticalGrid");
            testCase.verifyEqual(singleGrid.grid.z,lower.z);
            testCase.verifyEqual(singleGrid.reconstruct(singleGrid.project(x.^5)),x.^5,AbsTol=1e-12);
        end

        function arbitraryProfilesRequireContinuousInterfaceValues(testCase)
            grid = IMCompositeVerticalGrid([IMVerticalGrid.physicalDepth([-4 -1],9) IMVerticalGrid.physicalDepth([-1 0],5)]);
            z = grid.z;
            profiles = [ones(size(z)),z+1i*z.^2];
            space = IMGalerkinSpace(grid,profiles);
            testCase.verifyEqual(space.P*space.changeOfBasis,profiles,AbsTol=1e-12);
            testCase.verifyEqual(space.P(9,:),space.P(10,:));
            testCase.verifyEqual(space.Pz*space.changeOfBasis,[zeros(size(z)),1+2i*z],AbsTol=1e-11);
            profiles(10,2) = 0;
            testCase.verifyError(@() IMGalerkinSpace(grid,profiles),"IMGalerkinSpace:DiscontinuousProfiles");
        end

        function isolatedTouchesAndEndpointRootsLeaveOneElement(testCase)
            uniform = IMBackground.constantStratification(N0=5e-3,zDomain=[-4 0],surfaceCondition="freeSurface");
            space = IMGalerkinSpace.piecewiseChebyshev(uniform);
            testCase.verifyEmpty(space.grid.interfaces);
            testCase.verifyEqual(space.diagnostics.degree,136);
            testCase.verifyEqual(space.diagnostics.quadraturePoints,1536);
            testCase.verifyEqual(space.nModes,137);

            t = @(z) (z+2)/2;
            touching = makeBackground(@(z) 1+t(z).^2.*(1-t(z).^2),[-4 0]);
            space = IMGalerkinSpace.piecewiseChebyshev(touching,degree=4,quadraturePoints=13);
            testCase.verifyEmpty(space.grid.interfaces);
        end

        function multipleOrReversedCrossingsNeedExplicitDegrees(testCase)
            multiple = makeBackground(@(z) 1+(z+3).*(z+1)/4,[-4 0]);
            reversed = makeBackground(@(z) 1+(z+2)/4,[-4 0]);
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(multiple),"IMGalerkinSpace:DegreeRequired");
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(reversed),"IMGalerkinSpace:DegreeRequired");
            space = IMGalerkinSpace.piecewiseChebyshev(multiple,degree=[2 1 4],quadraturePoints=[5 7 13]);
            testCase.verifyEqual(space.grid.interfaces,[-3 -1],AbsTol=1e-11);
            testCase.verifyEqual(space.nModes,8);
            testCase.verifyEqual(space.P([5 12],:),space.P([6 13],:));
            testCase.verifyEqual(space.Q([5 12],:),space.Q([6 13],:));
            bottomLayer = IMGalerkinSpace.piecewiseChebyshev(reversed,degree=[2 4]);
            testCase.verifyEqual(bottomLayer.diagnostics.quadraturePoints,[5 9]);
            testCase.verifyEqual(bottomLayer.grid.interfaces,-2,AbsTol=1e-11);
        end

        function distinguishJumpsFromIntervalsOfEquality(testCase)
            jump = makeBackground(@(z) 1/2+(z < -2),[-4 0]);
            space = IMGalerkinSpace.piecewiseChebyshev(jump,breakpoints=-2,degree=[3 2],quadraturePoints=[9 5]);
            testCase.verifyEqual(space.grid.interfaces,-2);
            plateau = makeBackground(@(z) 1+max(-z-2,0),[-4 0]);
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(plateau,breakpoints=-2),"IMGalerkinSpace:AmbiguousInterfaces");
            one = IMGalerkinSpace.piecewiseChebyshev(plateau,breakpoints=-2,interfaces=[],degree=3,quadraturePoints=9);
            testCase.verifyEmpty(one.grid.interfaces);
        end

        function explicitInterfacesAndSmoothingOverrideDefaults(testCase)
            background = makeBackground(@(z) 1/4+12*(z/1000).^2,[-1000 0]);
            space = IMGalerkinSpace.piecewiseChebyshev(background,interfaces=-200,degree=[5 2],quadraturePoints=[17 9],smoothingLength=90);
            testCase.verifyEqual(space.grid.interfaces,-200);
            testCase.verifyEqual(space.grid.design.smoothingLength,90);
            testCase.verifyEqual(space.diagnostics.smoothingLength,90);
            testCase.verifyEqual(space.nModes,8);
            refined = IMGalerkinSpace.piecewiseChebyshev(space.grid,degree=[7 4],rankTolerance=1e-10);
            testCase.verifyEqual(refined.diagnostics.rankTolerance,1e-10);
            testCase.verifyEqual(refined.diagnostics.quadraturePoints,[17 9]);
            testCase.verifyEqual(refined.diagnostics.smoothingLength,90);
            testCase.verifyEqual(refined.nModes,12);
            testCase.verifyEqual(refined.reconstruct(refined.project(space.P)),space.P,AbsTol=1e-12);
        end

        function rejectInvalidOrConflictingInputs(testCase)
            grid = IMVerticalGrid.physicalDepth([-4 0],7);
            geometry = IMVerticalGrid(z=grid.z,weights=grid.weights);
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(geometry,degree=2),"IMGalerkinSpace:MissingCalculus");
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(grid),"IMGalerkinSpace:DegreeRequired");
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(grid,degree=2,smoothingLength=0),"IMGalerkinSpace:GridOptions");
            for p = {0,-1,1.5,[2 3]}
                testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(grid,degree=p{1}),"IMGalerkinSpace:InvalidDegree");
            end
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(grid,degree=7),"IMGalerkinSpace:InsufficientQuadrature");
            pair = IMCompositeVerticalGrid([grid IMVerticalGrid.physicalDepth([0 1],5)]);
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(pair,degree=[2 5]),"IMGalerkinSpace:InsufficientQuadrature");
            background = makeBackground(@(z) 1-(z+2)/4,[-4 0]);
            testCase.verifyError(@() IMGalerkinSpace.piecewiseChebyshev(background,degree=[2 3],quadraturePoints=9),"IMGalerkinSpace:InvalidQuadraturePoints");
        end
    end
end

function background = makeBackground(relativeN2,domain)
% Supply N2 in units of f0^2 so manufactured roots are controlled directly.
rotationRate = 7.2921e-5;
latitude = 33;
f = 2*rotationRate*sind(latitude);
background = IMBackground(N2=@(z) f^2*relativeN2(z),zDomain=domain,rotationRate=rotationRate,latitude=latitude,surfaceCondition="freeSurface");
end
