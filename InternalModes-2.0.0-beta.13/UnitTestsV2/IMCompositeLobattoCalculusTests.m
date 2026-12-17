classdef IMCompositeLobattoCalculusTests < matlab.unittest.TestCase
    % Check one-sided derivatives and continuous bottom primitives.

    methods (TestClassSetup)
        function addProviderPath(testCase)
            repoRoot = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(repoRoot));
        end
    end

    methods (Test)
        function continuousFieldHasTwoInterfaceSlopes(testCase)
            lower = IMVerticalGrid.physicalDepth([-8 -4],9);
            upper = IMVerticalGrid.physicalDepth([-4 -2],7);
            grid = IMCompositeVerticalGrid([lower upper]);
            calc = grid.calculus;
            t = grid.zUnique+4;
            uniqueValues = t+2*max(t,0);
            values = uniqueValues(grid.valueIndex);
            slopes = calc.differentiate(values);
            testCase.verifyEqual(slopes,[ones(9,1);3*ones(7,1)],AbsTol=1e-12);
            testCase.verifyEqual(grid.integrate(slopes.^2),4+9*2,AbsTol=1e-12);

            query = [-3;-4;-7;-2;-8];
            testCase.verifyEqual(calc.differentiateAt(values,query,side="lower"),[3;1;1;3;1],AbsTol=1e-12);
            testCase.verifyEqual(calc.differentiateAt(values,query,side="upper"),[3;3;1;3;1],AbsTol=1e-12);
            testCase.verifyEqual(calc.interpolationMatrix(-4,side="lower")*slopes,1,AbsTol=1e-12);
            testCase.verifyEqual(calc.interpolationMatrix(-4,side="upper")*slopes,3,AbsTol=1e-12);
            testCase.verifyError(@() calc.differentiateAt(values,-4),"IMCompositeLobattoCalculus:AmbiguousInterface");
            testCase.verifyError(@() calc.interpolationMatrix(-4),"IMCompositeLobattoCalculus:AmbiguousInterface");

            expectedIntegral = @(z) (z+4).^2/2+max(z+4,0).^2-8;
            primitive = calc.integrateFromBottom(values);
            testCase.verifyEqual(primitive.values,expectedIntegral(grid.z),AbsTol=1e-13);
            testCase.verifyEqual(primitive.evaluate(query),expectedIntegral(query),AbsTol=1e-13);
            testCase.verifyEqual(primitive.differentiate(),values,AbsTol=1e-13);
        end

        function mappedDerivativeUsesTheMetricAtQueryDepth(testCase)
            % The lower profile is linear in x. Its physical derivative q
            % is nonpolynomial in x, so interpolating sampled slopes fails.
            q = @(z) 1+(z+4)/2;
            x = @(z) z+4+(z+4).^2/4;
            lower = IMVerticalGrid.fromMetric(chebfun(q,[-4 -2]),5);
            upper = IMVerticalGrid.physicalDepth([-2 0],7);
            grid = IMCompositeVerticalGrid([lower upper]);
            values = [x(lower.z);3+4*(upper.z+2)]*[1 2i];
            query = [-0.4;-3.2;-2.5];
            expected = [3+4*1.6;x(query(2:3))]*[1 2i];
            slopes = [4;q(query(2:3))]*[1 2i];
            testCase.verifyEqual(grid.calculus.interpolationMatrix(query)*values,expected,AbsTol=1e-12);
            testCase.verifyEqual(grid.calculus.differentiateAt(values,query),slopes,AbsTol=1e-12);
        end

        function interpolatePhysicalDerivativeThroughHighestNativeDegree(testCase)
            q = @(z) 1+(z+4)/2;
            x = @(z) (z+4+(z+4).^2/4)/3;
            derivative = @(z) q(z).*[x(z).^4,1i*x(z).^3];
            lower = IMVerticalGrid.fromMetric(chebfun(q,[-4 -2]),5);
            upper = IMVerticalGrid.physicalDepth([-2 0],5);
            grid = IMCompositeVerticalGrid([lower upper]);
            samples = [derivative(lower.z);upper.z*[1 2i]];
            query = [-2;-3.21;-2.9];
            testCase.verifyEqual(lower.calculus.interpolateDerivative(derivative(lower.z),query),derivative(query),AbsTol=1e-13);
            testCase.verifyEqual(grid.calculus.interpolateDerivative(samples,query,side="lower"),derivative(query),AbsTol=1e-13);
            testCase.verifyEqual(grid.calculus.interpolateDerivative(samples,-2,side="upper"),[-2 -4i],AbsTol=1e-13);
            testCase.verifyError(@() grid.calculus.interpolateDerivative(samples,-2),"IMCompositeLobattoCalculus:AmbiguousInterface");
        end

        function primitiveAccumulatesUnscaledLocalIntegrals(testCase)
            % The coarse lower map makes the difference between the actual
            % Jacobian and the normalized quadrature measurable.
            lower = IMVerticalGrid.fromMetric(chebfun(@(z) exp(z+2),[-6 -2]),5);
            middle = IMVerticalGrid.physicalDepth([-2 -1],5);
            upper = IMVerticalGrid.physicalDepth([-1 0],7);
            grid = IMCompositeVerticalGrid([lower middle upper]);
            values = ones(grid.nPoints,1);
            primitive = grid.calculus.integrateFromBottom(values);
            [~,wx] = chebpts(5,[0 1-exp(-4)]);
            offset = wx(:).'*exp(-lower.z-2);
            testCase.verifyGreaterThan(abs(offset-lower.D),1e-3);
            testCase.verifyEqual(primitive.values(1),0);
            testCase.verifyEqual(primitive.values([5 6 10 11 17]),offset+[0;0;1;1;2],AbsTol=1e-12);
            query = [-1.43;-2;-0.55;-1;0];
            testCase.verifyEqual(primitive.evaluate(query),offset+query+2,AbsTol=1e-12);
            testCase.verifyEqual(primitive.differentiate(),values,AbsTol=1e-13);
        end

        function primitiveRetainsHighestMappedDegreeInEveryElement(testCase)
            q = @(z) 1+(z+4)/2;
            x = @(z) z+4+(z+4).^2/4;
            lower = IMVerticalGrid.fromMetric(chebfun(q,[-4 -2]),9);
            upper = IMVerticalGrid.fromMetric(chebfun(q,[-2 0]),7);
            grid = IMCompositeVerticalGrid([lower upper]);
            query = [-4;-3.69;-2.12;-2;-1.45;-0.08;0];
            values = zeros(grid.nPoints,1);
            expected = zeros(size(query));
            offset = 0;
            for e = 1:2
                rows = grid.elementRows{e};
                domain = grid.elements(e).zDomain;
                width = diff(x(domain));
                t = @(z) 2*(x(z)-x(domain(1)))/width-1;
                T = @(k,z) cos(k*acos(t(z)));
                m = numel(rows)-1;
                values(rows) = q(grid.z(rows)).*T(m,grid.z(rows));
                % The new T_{m+1} term aliases to T_{m-1} on these nodes.
                F = @(z) width/4*(T(m+1,z)/(m+1)-T(m-1,z)/(m-1));
                inside = query >= domain(1) & query <= domain(2);
                expected(inside) = offset+F(query(inside))-F(domain(1));
                offset = offset+F(domain(2))-F(domain(1));
            end
            for scale = {1,[1 2i]}
                samples = values*scale{1};
                primitive = grid.calculus.integrateFromBottom(samples);
                testCase.verifyEqual(primitive.evaluate(query),expected*scale{1},AbsTol=1e-12);
                testCase.verifyEqual(primitive.differentiate(),samples,AbsTol=1e-12);
            end
        end

        function rejectsMismatchedSamplesAndOutsideQueries(testCase)
            grid = IMCompositeVerticalGrid([IMVerticalGrid.physicalDepth([-2 -1],5) IMVerticalGrid.physicalDepth([-1 0],5)]);
            testCase.verifyError(@() grid.calculus.differentiate(grid.zUnique),"IMCompositeLobattoCalculus:InvalidSamples");
            testCase.verifyError(@() grid.calculus.integrateFromBottom(grid.zUnique),"IMCompositeLobattoCalculus:InvalidSamples");
            testCase.verifyError(@() grid.calculus.interpolationMatrix([-3;0]),"IMCompositeLobattoCalculus:OutsideDomain");
            testCase.verifyError(@() grid.calculus.differentiateAt(grid.z,1),"IMCompositeLobattoCalculus:OutsideDomain");
        end
    end
end
