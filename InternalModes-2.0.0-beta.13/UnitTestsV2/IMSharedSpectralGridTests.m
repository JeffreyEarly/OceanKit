classdef IMSharedSpectralGridTests < matlab.unittest.TestCase
    % Check the interface between spectral coefficients and grid samples.

    methods (TestClassSetup)
        function addRepositoryPath(testCase)
            root = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function everyMapSharesOneRuleWithTheSpectralSolve(testCase)
            domain = [-1200 -200];
            N2 = @(z) 1e-4*(1+0.3*cos(pi*(z+200)/1000));
            background = IMBackground(N2=N2,zDomain=domain,surfaceCondition="rigidLid");
            n = 41;
            grids = {IMVerticalGrid.physicalDepth(domain,n), IMVerticalGrid.wkb(background,n), ...
                IMVerticalGrid.bandwidth(background,n), IMVerticalGrid.bandwidth(background,n,smoothingLength=180), ...
                IMVerticalGrid.bandwidth(background,n,smoothingLength=0), ...
                IMVerticalGrid.fromMetric(chebfun(@(z) 1+(z/1000).^2,domain),n)};

            % The Dirichlet Laplacian spectrum is independent of the map.
            evp = IMEigenvalueProblem(zDomain=domain,p=1,q=0,r=1);
            for i = 1:numel(grids)
                grid = grids{i};
                basis = IMSolverSpectral(grid=grid).solveEVP(evp,nModes=2);
                solver = basis.solver;
                testCase.verifyEqual(basis.eigenvalues(:),(pi*(1:2).'/grid.D).^2,RelTol=2e-8);
                testCase.verifyEqual(solver.nEVP,n);
                testCase.verifyEqual(solver.zNative,flipud(grid.z));
                testCase.verifyEqual(solver.xNative,flipud(grid.calculus.nativeCoordinate));
                testCase.verifyEqual(solver.zNative([1 end]),flipud(domain(:)));
                testCase.verifyEqual(solver.xOfZ(grid.z),grid.calculus.nativeCoordinate);
                testCase.verifyEqual(solver.zOfX(solver.xNative),solver.zNative);

                [z,w,Dz] = solver.nativeDifferentiationRule(domain);
                [~,~,Dzz] = solver.nativeDifferentiationRule(domain,2);
                testCase.verifyEqual(z,grid.z);
                testCase.verifyEqual(w,grid.weights);
                testCase.verifyEqual(sum(w),grid.D,AbsTol=2e-12);
                testCase.verifyLessThan(norm(Dz-grid.calculus.firstDerivativeMatrix(),inf)/norm(Dz,inf),2e-11);
                testCase.verifyLessThan(norm(Dzz-grid.calculus.secondDerivativeMatrix(),inf)/norm(Dzz,inf),2e-11);
                % The derivative of x(z) is the metric on every map.
                q = grid.calculus.metricAtDepth(z);
                primitive = grid.calculus.integrateFromBottom(q);
                testCase.verifyEqual(primitive.values,flipud(solver.xNative),AbsTol=1e-11);
                testCase.verifyEqual(primitive.differentiate(),q,AbsTol=1e-13);
            end
        end

        function customMapUsesPhysicalDerivativesAndSuppliedWeights(testCase)
            domain = [-10 0];
            q = @(z) 2+z/10;
            x = @(z) 15+2*z+z.^2/20;
            source = IMVerticalGrid.fromMetric(chebfun(q,domain),25);
            % An asymmetric quadrature distinguishes reuse from recomputation.
            weights = source.weights;
            weights([6 12]) = weights([12 6]);
            grid = IMVerticalGrid(z=source.z,weights=weights,calculus=source.calculus);
            evp = IMEigenvalueProblem(zDomain=domain,p=1,q=0,r=1);
            solver = IMSolverSpectral(grid=grid).configuredForEVP(evp);
            [z,w] = solver.nativeQuadratureRule(domain);
            testCase.verifyEqual(z,grid.z);
            testCase.verifyEqual(w,weights);
            native = solver.zNative;
            testCase.verifyEqual(solver.integrateInnerProduct(native,q(native),domain),grid.integrate(q(z)),AbsTol=5e-13);
            bounds = [-8.9 -3];
            testCase.verifyEqual(solver.integrateInnerProduct(native,q(native),bounds),diff(x(bounds)),AbsTol=5e-13);
            testCase.verifyEqual(solver.integrateInnerProduct(native,1i*q(native),bounds),1i*diff(x(bounds)),AbsTol=5e-13);

            % Evaluate T2(2x/15-1) off grid. Its curvature includes q_z=1/10.
            query = [-10;-8.7;-4.3;-1.25;0];
            t = 2*x(query)/15-1;
            c = zeros(grid.nPoints,1);
            c(3) = 1;
            testCase.verifyEqual(solver.xOfZ(query),x(query),AbsTol=1e-13);
            testCase.verifyEqual(solver.zOfX(x(query)),query,AbsTol=1e-12);
            testCase.verifyTrue(all(isnan(solver.xOfZ([-11 1]))));
            testCase.verifyTrue(all(isnan(solver.zOfX([-1 16]))));
            testCase.verifyEqual(solver.evaluatePhysicalDerivative(c,query,1),8*t.*q(query)/15,AbsTol=1e-12);
            testCase.verifyEqual(solver.evaluatePhysicalDerivative(c,query,2),16*q(query).^2/225+8*t/150,AbsTol=1e-12);
            surfacePrimitive = solver.integrateGridValuesFromSurface(q(native));
            testCase.verifyEqual(solver.evaluateNativeModes(surfacePrimitive,query),15-x(query),AbsTol=1e-12);

            % Continuous mode normalization is independent of the swapped weights.
            basis = solver.solveEVP(evp,nModes=2);
            [zRef,wRef] = legpts(64,domain);
            testCase.verifyEqual(wRef(:).'*abs(basis.u(zRef)).^2/grid.D,ones(1,2),AbsTol=1e-11);
        end

        function smoothedMapPreservesWavePhysicsAndBulkPreparation(testCase)
            N2 = @(z) 1e-4*(1+0.5*cos(pi*z/1000));
            background = IMBackground(N2=N2,zDomain=[-1000 0],surfaceCondition="rigidLid");
            grid = IMVerticalGrid.bandwidth(background,49,smoothingLength=250);
            solver = IMSolverSpectral(grid=grid);
            k = [0 2e-4];
            [collection,diagnostics] = solver.solveWaveModesAtWavenumbers(background,k,nModes=3);
            testCase.verifyEqual(diagnostics.preparationCount,1);
            for i = 1:numel(k)
                evp = IMInternalModes.waveModesAtWavenumber(background,k=k(i));
                scalar = solver.solveEVP(evp,nModes=3);
                bulk = collection.bases{i};
                testCase.verifyEqual(bulk.solver.zNative,flipud(grid.z));
                [~,~,samples] = evp.assembleConfigured(bulk.solver);
                expected = (N2(bulk.solver.zNative)-background.f0^2)/background.g;
                testCase.verifyEqual(samples.r,expected,RelTol=1e-13);
                testCase.verifyEqual(bulk.eigenvalues,scalar.eigenvalues,RelTol=2e-8);
                testCase.verifyEqual(bulk.G(grid.z),scalar.G(grid.z),AbsTol=1e-9,RelTol=2e-7);
            end
        end

        function reconfigurationReusesTheMapAndUpdatesThePhysics(testCase)
            domain = [-1000 0];
            first = IMBackground(N2=@(z) 1e-4*exp(z/700),zDomain=domain,surfaceCondition="rigidLid");
            second = IMBackground.constantStratification(N0=.005,zDomain=domain,surfaceCondition="rigidLid");
            grid = IMVerticalGrid.wkb(first,41);
            solver = IMSolverSpectral(grid=grid);
            original = solver.configuredForEVP(IMInternalModes.waveModesAtWavenumber(first,k=1e-4));
            updated = original.configuredForEVP(IMInternalModes.waveModesAtWavenumber(second,k=2e-4));
            testCase.verifyEqual(updated.zNative,flipud(grid.z));
            testCase.verifyEqual(updated.physicalDerivativeMatrix(2),original.physicalDerivativeMatrix(2));
            testCase.verifyEqual(original.N2(grid.z),first.N2(grid.z));
            testCase.verifyEqual(updated.N2(grid.z),second.N2(grid.z));
        end

        function zeroAPVResponsesUseTheSuppliedMap(testCase)
            background = IMBackground.constantStratification(N0=.005,zDomain=[-1000 0],surfaceCondition="freeSurface");
            grid = IMVerticalGrid.fromMetric(chebfun(@(z) 1+z/4000,background.zDomain),41);
            problem = IMGeostrophicZeroAPVModes.atWavenumber(background,1e-4);
            basis = IMSolverSpectral(grid=grid).solveGeostrophicZeroAPVModes(problem);
            exact = IMSolverAnalytical().solveGeostrophicZeroAPVModes(problem);
            testCase.verifyEqual(basis.solver.zNative,flipud(grid.z));
            testCase.verifyEqual(basis.G(grid.z),exact.G(grid.z),AbsTol=1e-10);
            testCase.verifyEqual(basis.F(grid.z),exact.F(grid.z),AbsTol=1e-11);
        end

        function hydrostaticRootAcceptsAnExplicitMapForRefinement(testCase)
            background = IMBackground.constantStratification(N0=.005,zDomain=[-1000 0],surfaceCondition="rigidLid");
            grid = IMVerticalGrid.fromMetric(chebfun(@(z) 1+z/4000,background.zDomain),64);
            solver = IMSolverSpectral(grid=grid);
            [~,rootGrid,assessment] = IMInternalModesDiscreteTransform.hydrostaticRoot(background,7,solver=solver,refinementFactor=2);
            testCase.verifyEqual(assessment.convergence.candidateNEVP,grid.nPoints);
            testCase.verifyEqual(assessment.convergence.referenceNEVP,2*grid.nPoints);
            testCase.verifyEqual(rootGrid.z,linspace(-1000,0,7).',AbsTol=1e-7);
        end

        function incompatibleGridRequestsFailExplicitly(testCase)
            grid = IMVerticalGrid.physicalDepth([-1000 0],17);
            geometry = IMVerticalGrid(z=grid.z,weights=grid.weights,kind=grid.kind);
            small = IMVerticalGrid.physicalDepth(grid.zDomain,3);
            testCase.verifyError(@() IMSolverSpectral(grid=geometry),"IMSolverSpectral:MissingCalculus");
            testCase.verifyError(@() IMSolverSpectral(grid=small),"IMSolverSpectral:InvalidGridSize");
            testCase.verifyError(@() IMSolverSpectral(grid=grid,nEVP=64),"IMSolverSpectral:ConflictingGridOptions");
            testCase.verifyError(@() IMSolverSpectral(grid=grid,coordinateKind="z"),"IMSolverSpectral:ConflictingGridOptions");

            solver = IMSolverSpectral(grid=grid);
            evp = IMEigenvalueProblem(zDomain=[-1010 -10],p=1,q=0,r=1);
            testCase.verifyError(@() solver.configuredForEVP(evp),"IMSolverSpectral:GridDomainMismatch");
            background = IMBackground.constantStratification(N0=.005,zDomain=[-800 0],surfaceCondition="freeSurface");
            problem = IMGeostrophicZeroAPVModes.atWavenumber(background,1e-4);
            testCase.verifyError(@() solver.configuredForGeostrophicZeroAPVModes(problem),"IMSolverSpectral:GridDomainMismatch");
        end
    end
end
