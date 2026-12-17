classdef IMGalerkinSpaceTests < matlab.unittest.TestCase
    % Verify the depth-mean space and weak flux pairing independently of any EVP.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function everyMapPreservesTheSuppliedSpanAndItsCalculus(testCase)
            domain = [-1200 -200];
            N2 = @(z) 1e-4*(1+0.25*cos(pi*(z+200)/1000));
            background = IMBackground(N2=N2,zDomain=domain,surfaceCondition="freeSurface");
            n = 49;
            grids = {IMVerticalGrid.physicalDepth(domain,n), IMVerticalGrid.wkb(background,n), ...
                IMVerticalGrid.bandwidth(background,n), IMVerticalGrid.bandwidth(background,n,smoothingLength=180), ...
                IMVerticalGrid.bandwidth(background,n,smoothingLength=0), ...
                IMVerticalGrid.fromMetric(chebfun(@(z) 1+(z/1500).^2,domain),n)};

            for k = 1:numel(grids)
                grid = grids{k};
                D = grid.D;
                s = (grid.z-domain(1))/D;
                X = [ones(n,1),s,s.^2];
                space = IMGalerkinSpace(grid,X);
                P = space.P;
                T = space.changeOfBasis;
                testCase.verifyEqual(space.nModes,3);
                testCase.verifyEqual(P'*(grid.weights.*P)/D,eye(3),AbsTol=1e-13);
                testCase.verifyEqual(P(:,1),ones(n,1),AbsTol=1e-13);
                testCase.verifyEqual(P*T,X,AbsTol=1e-13);
                testCase.verifyEqual(space.project(X),T,AbsTol=1e-13);
                values = X*[1 2i;3-1i 0;-2 5];
                testCase.verifyEqual(space.reconstruct(space.project(values)),values,AbsTol=1e-12);

                % Return to the supplied monomials for independent analytical checks.
                testCase.verifyEqual(D*space.Pz*T,[zeros(n,1),ones(n,1),2*s],AbsTol=1e-9);
                testCase.verifyEqual(space.Q*T,[s,s.^2/2,s.^3/3],AbsTol=2e-12);
                testCase.verifyEqual(space.Q(1,:),zeros(1,3));
                testCase.verifyEqual(D*space.primitive.differentiate(),P,AbsTol=1e-13);
                b = space.projectFluxDivergence(s.^2,surfaceFlux=1,bottomFlux=0);
                testCase.verifyEqual(D*T'*b,[1;2/3;1/2],AbsTol=1e-10);
            end
        end

        function primitiveRetainsTheHighestMappedDegree(testCase)
            % With y=z+4, x=y+y^2/4 spans [0,3]. The mapped integrand is T_{n-1}/D.
            n = 17;
            q = @(z) 1+(z+4)/2;
            grid = IMVerticalGrid.fromMetric(chebfun(q,[-4 -2]),n);
            profile = q(grid.z).*(-1).^(n-1:-1:0).';
            space = IMGalerkinSpace(grid,profile);
            testCase.verifyEqual(space.nModes,1);
            testCase.verifySize(space.primitive.coefficients,[n+1 1]);
            testCase.verifyEqual(space.primitive.coefficients(end)*space.changeOfBasis,3/(4*n*grid.D),AbsTol=1e-14);
            testCase.verifyEqual(grid.D*space.primitive.differentiate(),space.P,AbsTol=1e-13);
            testCase.verifyGreaterThan(norm(grid.D*grid.calculus.differentiate(space.Q)-space.P,inf),1);
        end

        function boundaryAndVolumeFluxesAreIndependent(testCase)
            grid = IMVerticalGrid.physicalDepth([-8 -2],17);
            s = (grid.z+8)/grid.D;
            space = IMGalerkinSpace(grid,[ones(size(s)),s,s.^2]);
            % Test J=(2+s^2) against 1, s, s^2. Its volume terms are
            % minus the integrals of (2+s^2) times 0, 1, 2s over [0,1].
            J = (2+s.^2)*[1 2-3i];
            Js = [5 -3i];
            Jb = [3+1i 2];
            volume = space.projectFluxDivergence(J,surfaceFlux=0,bottomFlux=0);
            boundary = space.projectFluxDivergence(zeros(size(J)),surfaceFlux=Js,bottomFlux=Jb);
            b = space.projectFluxDivergence(J,surfaceFlux=Js,bottomFlux=Jb);
            testCase.verifyEqual(grid.D*space.changeOfBasis'*volume,[0;-7/3;-5/2]*[1 2-3i],AbsTol=1e-12);
            testCase.verifyEqual(grid.D*space.changeOfBasis'*boundary,[Js-Jb;Js;Js],AbsTol=1e-12);
            testCase.verifyEqual(b,volume+boundary,AbsTol=1e-13);
            testCase.verifyEqual(b(1,:),(Js-Jb)/grid.D,AbsTol=1e-13);
        end

        function changingCoordinatesPreservesPhysicalProjections(testCase)
            source = IMVerticalGrid.physicalDepth([-5 -1],21);
            % Deliberately change the weights to distinguish the supplied pairing.
            w = source.weights;
            w([2 10]) = w([10 2]);
            grid = IMVerticalGrid(z=source.z,weights=w,calculus=source.calculus);
            s = (grid.z+5)/grid.D;
            X = [ones(size(s)),s,s.^2];
            original = IMGalerkinSpace(grid,X);
            rotated = IMGalerkinSpace(grid,X*[1 1i 0;-2i 0 1;0 1 1i]);
            values = [exp(s),sin(3*s)+1i*s.^4];
            a = rotated.project(values);
            testCase.verifyEqual(a,rotated.P'*(w.*values)/grid.D,AbsTol=1e-13);
            testCase.verifyEqual(rotated.reconstruct(a),original.reconstruct(original.project(values)),AbsTol=1e-12);

            b = rotated.projectFluxDivergence(values,surfaceFlux=2i,bottomFlux=[1 -2]);
            reference = original.projectFluxDivergence(values,surfaceFlux=2i,bottomFlux=[1 -2]);
            testCase.verifyEqual(rotated.reconstruct(b),original.reconstruct(reference),AbsTol=1e-11);
            constant = rotated.project(ones(size(s)));
            testCase.verifyEqual(constant'*b,(2i-[1 -2])/grid.D,AbsTol=1e-12);
        end

        function nonnegativeDiffusivityDissipatesEnergy(testCase)
            grid = IMVerticalGrid.fromMetric(chebfun(@(z) 1+z.^2,[-1 0]),33);
            z = grid.z;
            space = IMGalerkinSpace(grid,[1+1i*z,z.^2,exp(z)]);
            a = [1 2i;3-1i 0;-2 5];
            shear = space.Pz*a;
            K = 0.01*(1+z).^2;
            b = space.projectFluxDivergence(K.*shear,surfaceFlux=0,bottomFlux=0);
            dissipation = shear'*((grid.weights.*K).*shear)/grid.D;
            testCase.verifyEqual(a'*b,-dissipation,AbsTol=1e-11);
            testCase.verifyLessThanOrEqual(real(diag(a'*b)),zeros(2,1));
        end

        function integrationByPartsConvergesWithQuadrature(testCase)
            % J=exp(z) has J_z=J. With a constant test the weak result is
            % exact, while the direct derivative pairing has quadrature error.
            errors = zeros(1,2);
            counts = [7 129];
            for k = 1:2
                grid = IMVerticalGrid.fromMetric(chebfun(@(z) exp(z),[-4 0]),counts(k));
                space = IMGalerkinSpace(grid,ones(size(grid.z)));
                b = space.projectFluxDivergence(exp(grid.z),surfaceFlux=1,bottomFlux=exp(-4));
                testCase.verifyEqual(b,(1-exp(-4))/grid.D,AbsTol=1e-12);
                errors(k) = abs(b-space.project(exp(grid.z)));
                traceError = abs(space.Q(end)-grid.integrate(space.P)/grid.D);
                testCase.verifyEqual(space.diagnostics.surfaceTraceError,traceError,AbsTol=1e-15);
                if k == 1, testCase.verifyGreaterThan(traceError,1e-5); end
            end
            testCase.verifyGreaterThan(errors(1),1e-5);
            testCase.verifyLessThan(errors(2),1e-12);
        end

        function rankIsMeasuredBeforeOrthogonalization(testCase)
            grid = IMVerticalGrid.physicalDepth([-1 1],33);
            X = [ones(size(grid.z)),1+1e-9*grid.z];
            space = IMGalerkinSpace(grid,X);
            info = space.diagnostics;
            % The two weighted unit columns are almost parallel. Their
            % small singular value would be lost in a normal matrix.
            testCase.verifyEqual(info.rank,2);
            testCase.verifyEqual(info.rankTolerance,1e-12);
            testCase.verifyEqual(info.conditionNumber,2*sqrt(3)*1e9,RelTol=2e-6);
            testCase.verifyEqual(info.singularValues(1)/info.singularValues(2),info.conditionNumber);
            testCase.verifyLessThan(info.orthogonalityError,1e-13);
            testCase.verifyEqual(space.reconstruct(space.changeOfBasis),X,AbsTol=1e-13);
            testCase.verifyEqual(space.Pz(:,1),zeros(size(grid.z)));
            testCase.verifyError(@() IMGalerkinSpace(grid,X,rankTolerance=1e-8),"IMGalerkinSpace:RankDeficient");
            testCase.verifyError(@() IMGalerkinSpace(grid,[X,X(:,1)]),"IMGalerkinSpace:RankDeficient");
            testCase.verifyError(@() IMGalerkinSpace(grid,zeros(size(grid.z))),"IMGalerkinSpace:RankDeficient");
            testCase.verifyError(@() IMGalerkinSpace(grid,ones(grid.nPoints,grid.nPoints+1)),"IMGalerkinSpace:RankDeficient");
        end

        function changingUnitsPreservesRankAndComplexPhase(testCase)
            grid = IMVerticalGrid.physicalDepth([-1 1],33);
            z = grid.z;
            X = [1i*ones(size(z)),z+2i*z.^2,-z.^2];
            scales = [1e-200 1e200 7];
            reference = IMGalerkinSpace(grid,X);
            space = IMGalerkinSpace(grid,X.*scales);
            testCase.verifyEqual(space.diagnostics.rank,3);
            testCase.verifyEqual(space.diagnostics.columnRMS./scales,[1 sqrt(1/3+4/5) sqrt(1/5)],AbsTol=1e-14);
            testCase.verifyEqual(space.diagnostics.singularValues,reference.diagnostics.singularValues,AbsTol=1e-14);
            testCase.verifyEqual(space.P,reference.P,AbsTol=1e-13);
            testCase.verifyEqual(space.P(:,1),1i*ones(size(z)),AbsTol=1e-14);
            testCase.verifyEqual(space.reconstruct(space.changeOfBasis)./scales,X,AbsTol=1e-13);
            testCase.verifyGreaterThan(real(diag(space.changeOfBasis)),zeros(3,1));
            testCase.verifyEqual(tril(space.changeOfBasis,-1),zeros(3));
        end

        function invalidInputsExplainTheMissingInformation(testCase)
            grid = IMVerticalGrid.physicalDepth([-1 0],9);
            z = grid.z;
            geometry = IMVerticalGrid(z=z,weights=grid.weights);
            testCase.verifyError(@() IMGalerkinSpace(geometry,z),"IMGalerkinSpace:MissingCalculus");
            weights = grid.weights;
            weights(2) = weights(2)+weights(1);
            weights(1) = 0;
            zeroWeight = IMVerticalGrid(z=z,weights=weights,calculus=grid.calculus);
            testCase.verifyError(@() IMGalerkinSpace(zeroWeight,z),"IMGalerkinSpace:InvalidWeights");
            testCase.verifyError(@() IMGalerkinSpace(grid,z.'),"IMGalerkinSpace:InvalidProfiles");
            testCase.verifyError(@() IMGalerkinSpace(grid,zeros(9,0)),"IMGalerkinSpace:InvalidProfiles");
            testCase.verifyError(@() IMGalerkinSpace(grid,NaN(size(z))),"MATLAB:validators:mustBeFinite");
            space = IMGalerkinSpace(grid,[ones(size(z)),z]);
            testCase.verifyError(@() space.project(z.'),"IMGalerkinSpace:SampleMismatch");
            testCase.verifyError(@() space.reconstruct(z),"IMGalerkinSpace:CoefficientMismatch");
            testCase.verifyError(@() space.projectFluxDivergence(z.',surfaceFlux=0,bottomFlux=0),"IMGalerkinSpace:SampleMismatch");
            testCase.verifyError(@() space.projectFluxDivergence(z,surfaceFlux=0),"IMGalerkinSpace:MissingBoundaryFlux");
            testCase.verifyError(@() space.projectFluxDivergence([z z],surfaceFlux=[1;2],bottomFlux=0),"IMGalerkinSpace:BoundaryFluxMismatch");
            testCase.verifyError(@() space.projectFluxDivergence(z,surfaceFlux=0,bottomFlux=[1 2]),"IMGalerkinSpace:BoundaryFluxMismatch");
        end
    end
end
