classdef IMVerticalGridCalculusTests < matlab.unittest.TestCase
    % Check sampled calculus against independently known physical functions.

    methods (TestClassSetup)
        function addProviderPath(testCase)
            repoRoot = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(repoRoot));
        end
    end

    methods (Test)
        function singleNodalQuerySelectsExactlyOneRow(testCase)
            grid = IMVerticalGrid.physicalDepth([-8 -2],5);
            testCase.verifyEqual(grid.calculus.interpolationMatrix(-2),[0 0 0 0 1]);
            testCase.verifyEqual(grid.calculus.interpolationMatrix(grid.z),eye(5));
        end

        function physicalDepthCalculusPreservesComplexColumns(testCase)
            grid = IMVerticalGrid.physicalDepth([-8 -2],17);
            calculus = grid.calculus;
            zQuery = [-8;-7.25;-4;-2];
            s = @(z) (z+8)/6;
            profiles = @(t) [1+2*t-t.^3,3-1i*t.^2];
            derivatives = @(t) [(2-3*t.^2)/6,-1i*t/3];
            values = profiles(s(grid.z));

            testCase.verifyEqual(calculus.interpolationMatrix(zQuery)*values,profiles(s(zQuery)),AbsTol=1e-12);
            testCase.verifyEqual(calculus.firstDerivativeMatrix()*values,derivatives(s(grid.z)),AbsTol=1e-11);
            testCase.verifyEqual(calculus.differentiate(values),derivatives(s(grid.z)),AbsTol=1e-11);
            testCase.verifyEqual(calculus.endpointTraces(values),profiles([0;1]));
            testCase.verifyEqual(calculus.endpointTraces(values,derivativeOrder=1),derivatives([0;1]),AbsTol=1e-11);

            t = s(zQuery);
            expectedIntegral = 6*[7/4-t-t.^2+t.^4/4,3*(1-t)-1i*(1-t.^3)/3];
            testCase.verifyEqual(calculus.integrateFromSurface(values,zQuery),expectedIntegral,AbsTol=1e-11);
            primitive = calculus.integrateFromBottom(values);
            testCase.verifyEqual(primitive.evaluate(zQuery),expectedIntegral(1,:)-expectedIntegral,AbsTol=1e-12);
            testCase.verifyEqual(primitive.values(end,:),grid.integrate(values),AbsTol=1e-12);
            testCase.verifyEqual(primitive.differentiate(),values,AbsTol=1e-13);
        end

        function exponentialWKBCalculusUsesThePhysicalJacobian(testCase)
            zDomain = [-1350 -150];
            b = 300;
            exponential = @(z) exp((z-zDomain(2))/b);
            background = IMBackground(N2=@(z) 1e-4*exponential(z).^2,zDomain=zDomain,surfaceCondition="freeSurface");
            grid = IMVerticalGrid.wkb(background,33);
            calculus = grid.calculus;
            zQuery = [zDomain(1);-1160;-725;-281;zDomain(2)];
            profiles = @(e) [e.^2+1i*e,1-2*e];
            derivatives = @(e) [2*e.^2+1i*e,-2*e]/b;
            values = profiles(exponential(grid.z));

            testCase.verifyEqual(calculus.firstDerivativeMatrix()*values,derivatives(exponential(grid.z)),AbsTol=5e-12);
            testCase.verifyEqual(calculus.differentiate(values),derivatives(exponential(grid.z)),AbsTol=5e-12);
            e = exponential(grid.z);
            testCase.verifyEqual(calculus.secondDerivativeMatrix()*values,[4*e.^2+1i*e,-2*e]/b^2,AbsTol=5e-12);
            [q,qz] = calculus.metricAtDepth(zQuery.');
            testCase.verifyEqual(q,0.01*exponential(zQuery.'),AbsTol=1e-14);
            testCase.verifyEqual(qz,q/b,AbsTol=1e-15);
            testCase.verifyEqual(calculus.interpolationMatrix(zQuery)*values,profiles(exponential(zQuery)),AbsTol=5e-12);
            testCase.verifyEqual(calculus.endpointTraces(values,derivativeOrder=1),derivatives(exponential(zDomain(:))),AbsTol=5e-12);
            e = exponential(zQuery);
            expectedIntegral = [b*(1-e.^2)/2+1i*b*(1-e),zDomain(2)-zQuery-2*b*(1-e)];
            testCase.verifyEqual(calculus.integrateFromSurface(values,zQuery),expectedIntegral,AbsTol=2e-7);

            [zQuad,wQuad] = calculus.quadratureRule(9);
            eBottom = exponential(zDomain(1));
            xQuad = 2*(exponential(zQuad)-eBottom)/(1-eBottom)-1;
            polynomial = legendre(9,xQuad.');
            testCase.verifyLessThan(max(abs(polynomial(1,:))),2e-11);
            testCase.verifyGreaterThan(min(wQuad),0);
            testCase.verifyEqual(wQuad.'*exponential(zQuad),b*(1-eBottom),AbsTol=2e-9);
        end

        function strongSmoothedBandwidthMatchesIndependentFilterAndWeakPairing(testCase)
            zDomain = [-1000 0];
            D = diff(zDomain);
            Ls = 90;
            k = pi/D;
            meanN2 = 5e-5;
            amplitude = 0.995*meanN2;
            N2 = @(z) meanN2+amplitude*cos(k*(z-zDomain(1)));
            background = IMBackground(N2=N2,zDomain=zDomain,rotationRate=0,surfaceCondition="freeSurface");
            grid = IMVerticalGrid.smoothedBandwidth(background,65,smoothingLength=Ls);
            calculus = grid.calculus;

            % Zero rotation gives B=N2. This cosine has an exact Neumann-filter response.
            filteredAmplitude = amplitude/(1+(Ls*k)^2);
            metric = @(z) sqrt(meanN2+filteredAmplitude*cos(k*(z-zDomain(1))));
            coordinateLength = integral(metric,zDomain(1),zDomain(2),RelTol=1e-13,AbsTol=1e-13);
            coordinate = @(z) arrayfun(@(depth) integral(metric,zDomain(1),depth,RelTol=1e-13,AbsTol=1e-13),z)/coordinateLength;
            zQuery = [-998;-849;-513;-191;-4];
            s = coordinate(grid.z);
            sQuery = coordinate(zQuery);
            values = [1+s,s.^2];
            expectedDerivatives = (metric(grid.z)/coordinateLength).*[ones(size(s)),2*s];
            Dz = calculus.firstDerivativeMatrix();

            testCase.verifyEqual(Dz*values,expectedDerivatives,AbsTol=2e-10);
            qz = -k*filteredAmplitude*sin(k*(grid.z-zDomain(1)))./(2*metric(grid.z));
            second = qz/coordinateLength.*[ones(size(s)),2*s] + (metric(grid.z)/coordinateLength).^2.*[0 2];
            testCase.verifyEqual(calculus.secondDerivativeMatrix()*values,second,AbsTol=1e-10);
            testCase.verifyEqual(calculus.interpolationMatrix(zQuery)*values,[1+sQuery,sQuery.^2],AbsTol=2e-11);
            testCase.verifyEqual(calculus.integrateFromSurface(ones(size(s)),zQuery),-zQuery,AbsTol=2e-6);

            % Verify the physical integration-by-parts identity on resolved profiles.
            u = values(:,1);
            v = values(:,2);
            weakBoundary = sum(grid.weights.*((Dz*u).*v+u.*(Dz*v)));
            testCase.verifyEqual(weakBoundary,u(end)*v(end)-u(1)*v(1),AbsTol=2e-8);

            [zQuad,wQuad] = calculus.quadratureRule(11);
            polynomial = legendre(11,2*coordinate(zQuad).'-1);
            testCase.verifyLessThan(max(abs(polynomial(1,:))),2e-10);
            testCase.verifyEqual(wQuad.'*metric(zQuad),coordinateLength,AbsTol=2e-10);

            nFine = 41;
            [zFine,wFine,DzFine,refined] = calculus.lobattoRule(nFine);
            sFine = coordinate(zFine);
            expectedNodes = (1-cos(pi*(0:nFine-1).'/(nFine-1)))/2;
            testCase.verifyEqual(zFine([1 end]).',zDomain);
            testCase.verifyEqual(sFine,expectedNodes,AbsTol=2e-11);
            testCase.verifyEqual(sum(wFine),D,AbsTol=5e-10);
            testCase.verifyEqual(DzFine*sFine,metric(zFine)/coordinateLength,AbsTol=2e-10);
            testCase.verifyEqual(refined.metricAtDepth(zFine),metric(zFine),AbsTol=2e-12);
            testCase.verifyEqual(refined.firstDerivativeMatrix(),DzFine);

            restored = IMLobattoCalculus.fromSnapshot(calculus.snapshot());
            testCase.verifyEqual(restored.firstDerivativeMatrix(),Dz);
            testCase.verifyEqual(restored.secondDerivativeMatrix(),calculus.secondDerivativeMatrix(),AbsTol=1e-11);
            testCase.verifyEqual(restored.interpolationMatrix(zQuery),calculus.interpolationMatrix(zQuery));
            [restoredZ,restoredWeights] = restored.quadratureRule(11);
            testCase.verifyEqual(restoredZ,zQuad);
            testCase.verifyEqual(restoredWeights,wQuad);
        end

        function bottomPrimitivePreservesTheHighestMappedDegree(testCase)
            % x=y+y^2/4 on y=z+4 in [0,2]. Then x spans [0,3].
            q = @(z) 1+(z+4)/2;
            x = @(z) z+4+(z+4).^2/4;
            t = @(z) 2*x(z)/3-1;
            T = @(k,z) cos(k*acos(t(z)));
            query = [-4;-3.89;-3.4;-2.25;-2];
            for n = [16 17]
                grid = IMVerticalGrid.fromMetric(chebfun(q,[-4 -2]),n);
                calc = grid.calculus;
                m = n-1;
                high = q(grid.z).*T(m,grid.z);
                primitive = calc.integrateFromBottom(high);
                % Integrate T_m analytically, including the degree m+1 term.
                F = @(z) (3/4)*(T(m+1,z)/(m+1)-T(m-1,z)/(m-1));
                testCase.verifySize(primitive.coefficients,[n+1 1]);
                testCase.verifyEqual(primitive.coefficients(end),3/(4*n),AbsTol=2e-14);
                testCase.verifyEqual(primitive.values,F(grid.z)-F(-4),AbsTol=5e-14);
                testCase.verifyEqual(primitive.evaluate(query),F(query)-F(-4),AbsTol=5e-14);
                testCase.verifyEqual(primitive.differentiate(),high,AbsTol=5e-14);
                testCase.verifyGreaterThan(norm(calc.differentiate(primitive.values)-high,inf),1);

                values = [high,q(grid.z)+2i*high,1i*grid.z];
                primitive = calc.integrateFromBottom(values);
                testCase.verifyEqual(primitive.values(1,:),zeros(1,3));
                testCase.verifyEqual(primitive.evaluate(query(1)),zeros(1,3));
                testCase.verifyEqual(primitive.differentiate(),values,AbsTol=5e-14);
                atQuery = primitive.evaluate(query);
                testCase.verifyEqual(atQuery(:,2),x(query)+2i*(F(query)-F(-4)),AbsTol=2e-13);
            end
        end

        function primitiveUsesTheUnscaledJacobian(testCase)
            % On this deliberately coarse map the two weight conventions
            % give measurably different integrals of a constant.
            grid = IMVerticalGrid.fromMetric(chebfun(@(z) exp(z),[-4 0]),5);
            values = ones(size(grid.z));
            primitive = grid.calculus.integrateFromBottom(values);
            [~,wx] = chebpts(5,[0 1-exp(-4)]);
            raw = wx(:).'*exp(-grid.z);
            testCase.verifyEqual(grid.integrate(values),4,AbsTol=1e-14);
            testCase.verifyGreaterThan(abs(raw-4),1e-3);
            testCase.verifyEqual(primitive.values(end),raw,AbsTol=1e-12);
            testCase.verifyEqual(primitive.differentiate(),values,AbsTol=3e-14);
        end

        function metricDerivativeMustExistAtTheEvaluationPoint(testCase)
            smooth = IMVerticalGrid.fromMetric(chebfun(@(z) 1+z.^2,[-1 0 1]),17);
            [~,qz] = smooth.calculus.metricAtDepth(0);
            testCase.verifyEqual(qz,0,AbsTol=1e-13);

            kink = IMVerticalGrid.fromMetric(chebfun(@(z) 1+abs(z),[-1 0 1]),17);
            [~,qz] = kink.calculus.metricAtDepth([-0.5 0.5]);
            testCase.verifyEqual(qz,[-1 1],AbsTol=1e-13);
            testCase.verifyError(@() kink.calculus.secondDerivativeMatrix(),"IMLobattoCalculus:InvalidMetricDerivative");
            evp = IMEigenvalueProblem(zDomain=[-1 1],p=1,q=0,r=1);
            solver = IMSolverSpectral(grid=kink);
            testCase.verifyError(@() solver.configuredForEVP(evp),"IMLobattoCalculus:InvalidMetricDerivative");
        end

        function calculusRequiresAnExplicitRepresentation(testCase)
            grid = IMVerticalGrid.physicalDepth([-1 0],9);
            geometryOnly = IMVerticalGrid(z=grid.z,weights=grid.weights,kind=grid.kind,design=grid.design);
            testCase.verifyEmpty(geometryOnly.calculus);

            calculus = grid.calculus;
            snapshot = calculus.snapshot();
            snapshot.version = [];
            testCase.verifyError(@() IMLobattoCalculus.fromSnapshot(snapshot),"IMLobattoCalculus:InvalidSnapshot");
            testCase.verifyError(@() calculus.interpolationMatrix([-2;-0.5]),"IMLobattoCalculus:OutsideDomain");
            testCase.verifyError(@() calculus.metricAtDepth(1),"IMLobattoCalculus:OutsideDomain");
            testCase.verifyError(@() calculus.integrateFromBottom(grid.z.'),"IMLobattoCalculus:SampleMismatch");
            testCase.verifyError(@() calculus.differentiate(zeros(8,2)),"IMLobattoCalculus:SampleMismatch");
            testCase.verifyError(@() calculus.integrateFromBottom(NaN(size(grid.z))),"MATLAB:validators:mustBeFinite");
            primitive = calculus.integrateFromBottom(grid.z);
            testCase.verifyError(@() primitive.evaluate(-2),"IMLobattoCalculus:OutsideDomain");
        end
    end
end
