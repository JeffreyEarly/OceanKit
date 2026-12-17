classdef IMCompositeVerticalGridTests < matlab.unittest.TestCase
    % Check element geometry, quadrature and whole-column bandwidth maps.

    methods (TestClassSetup)
        function addProviderPath(testCase)
            repoRoot = fileparts(fileparts(mfilename("fullpath")));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(repoRoot));
        end
    end

    methods (Test)
        function adjoiningElementsKeepBothQuadratureRows(testCase)
            lower = IMVerticalGrid.physicalDepth([-9 -6],7);
            middle = IMVerticalGrid.fromMetric(chebfun(@(z) 1+(z+6)/3,[-6 -3]),6);
            upper = IMVerticalGrid.physicalDepth([-3 -1],5);
            elements = [lower middle upper];
            grid = IMCompositeVerticalGrid(elements);

            testCase.verifyEqual(grid.zDomain,[-9 -1]);
            testCase.verifyEqual(grid.D,8);
            testCase.verifyEqual(grid.interfaces(:),[-6;-3]);
            testCase.verifyEqual(grid.nPoints,18);
            testCase.verifyEqual(grid.z([1 7 8 13 14 18]),[-9;-6;-6;-3;-3;-1]);
            testCase.verifyEqual(grid.zUnique,unique(grid.z));
            testCase.verifyEqual(grid.valueIndex,[1:7 7:12 12:16].');
            testCase.verifyEqual(grid.zUnique(grid.valueIndex),grid.z);
            testCase.verifyGreaterThan(min(grid.weights),0);
            for e = 1:numel(elements)
                rows = grid.elementRows{e};
                testCase.verifyEqual(grid.z(rows),elements(e).z);
                testCase.verifyEqual(grid.weights(rows),elements(e).weights);
                testCase.verifyEqual(sum(grid.weights(rows)),elements(e).D,AbsTol=1e-14);
            end
            testCase.verifyEqual(grid.integrate(ones(grid.nPoints,1)),grid.D,AbsTol=1e-14);
            testCase.verifyError(@() grid.integrate(grid.zUnique),"IMCompositeVerticalGrid:SampleMismatch");
        end

        function singleElementReproducesTheOriginalGrid(testCase)
            background = IMBackground(N2=@(z) 1e-5+3e-5*exp(z/300),zDomain=[-800 0],surfaceCondition="freeSurface");
            child = IMVerticalGrid.bandwidth(background,13);
            grid = IMCompositeVerticalGrid.bandwidth(background,nPoints=13);
            testCase.verifyEmpty(grid.interfaces);
            testCase.verifyEqual(grid.z,child.z,AbsTol=1e-10);
            testCase.verifyEqual(grid.weights,child.weights,RelTol=1e-12);
            testCase.verifyEqual(grid.zUnique,grid.z);
            values = [grid.z/800,exp(1i*grid.z/800)];
            testCase.verifyEqual(grid.calculus.differentiate(values),child.calculus.differentiate(values),AbsTol=1e-13);
            primitive = grid.calculus.integrateFromBottom(values);
            reference = child.calculus.integrateFromBottom(values);
            testCase.verifyEqual(primitive.values,reference.values,AbsTol=1e-10);
            testCase.verifyEqual(primitive.evaluate(-125),reference.evaluate(-125),AbsTol=1e-10);
        end

        function bandwidthIsFilteredBeforeSplitting(testCase)
            % At zero rotation, B = N2. This cosine has a known Neumann
            % filter response with nonzero slope at the element interface.
            k = pi/1000;
            N2 = @(z) 5e-5+4e-5*cos(k*(z+1000));
            background = IMBackground(N2=N2,zDomain=[-1000 0],rotationRate=0,surfaceCondition="freeSurface");
            counts = [17 9];
            for requested = {0,90,[]}
                Ls = requested{1};
                if isempty(Ls)
                    grid = IMCompositeVerticalGrid.bandwidth(background,interfaces=-450,nPoints=counts,breakpoints=-200);
                    Ls = 2.5*1000/sum(counts-1);
                else
                    grid = IMCompositeVerticalGrid.bandwidth(background,interfaces=-450,nPoints=counts,smoothingLength=Ls,breakpoints=-200);
                end
                q = @(z) sqrt(5e-5+4e-5*cos(k*(z+1000))/(1+(Ls*k)^2));
                testCase.verifyEqual(grid.interfaces,-450);
                testCase.verifyEqual(grid.design.smoothingLength,Ls,RelTol=1e-14);
                testCase.verifyEqual(background.N2(grid.z),N2(grid.z));
                for e = 1:2
                    child = grid.elements(e);
                    testCase.verifyEqual(child.nPoints,counts(e));
                    testCase.verifyEqual(child.calculus.metricAtDepth(child.z),q(child.z),AbsTol=2e-12);
                    x = arrayfun(@(z) integral(q,child.z(1),z,RelTol=1e-13,AbsTol=1e-13),child.z);
                    expected = (1-cos(pi*(0:counts(e)-1).'/(counts(e)-1)))/2;
                    testCase.verifyEqual(x/x(end),expected,AbsTol=2e-11);
                    [~,wx] = chebpts(counts(e));
                    weights = wx(:)./q(child.z);
                    testCase.verifyEqual(child.weights,child.D*weights/sum(weights),RelTol=2e-10);
                end
            end
        end

        function rawBandwidthUsesEachSideOfAStratificationJump(testCase)
            N2 = @(z) 1e-6+3e-6*(z >= -200);
            background = IMBackground(N2=N2,zDomain=[-1000 0],rotationRate=0,surfaceCondition="freeSurface");
            grid = IMCompositeVerticalGrid.bandwidth(background,interfaces=-200,nPoints=[17 9],smoothingLength=0,breakpoints=-200);
            % Each local metric is constant up to and including its own endpoint.
            for e = 1:2
                child = grid.elements(e);
                physical = IMVerticalGrid.physicalDepth(child.zDomain,child.nPoints);
                testCase.verifyEqual(child.calculus.metricAtDepth(-200),e*1e-3,AbsTol=1e-14);
                testCase.verifyEqual(child.z,physical.z,AbsTol=1e-10);
                testCase.verifyEqual(child.weights,physical.weights,RelTol=1e-12);
            end
        end

        function rejectsInvalidElementsAndGeometry(testCase)
            lower = IMVerticalGrid.physicalDepth([-4 -2],5);
            upper = IMVerticalGrid.physicalDepth([-2 0],5);
            testCase.verifyError(@() IMCompositeVerticalGrid(IMVerticalGrid.empty(1,0)),"IMCompositeVerticalGrid:InvalidElements");
            testCase.verifyError(@() IMCompositeVerticalGrid([upper lower]),"IMCompositeVerticalGrid:NonAdjacentElements");
            for start = [-2.1 -1.9]
                misplaced = IMVerticalGrid.physicalDepth([start 0],5);
                testCase.verifyError(@() IMCompositeVerticalGrid([lower misplaced]),"IMCompositeVerticalGrid:NonAdjacentElements");
            end
            geometryOnly = IMVerticalGrid(z=upper.z,weights=upper.weights);
            testCase.verifyError(@() IMCompositeVerticalGrid([lower geometryOnly]),"IMCompositeVerticalGrid:InvalidCalculus");
            zeroWeight = IMVerticalGrid(z=upper.z,weights=[0;0.5;0.5;0.5;0.5],calculus=upper.calculus);
            testCase.verifyError(@() IMCompositeVerticalGrid([lower zeroWeight]),"IMCompositeVerticalGrid:InvalidWeights");
        end

        function rejectsInvalidBandwidthPartitions(testCase)
            background = IMBackground.constantStratification(N0=5e-3,zDomain=[-4 0],surfaceCondition="freeSurface");
            for interfaces = {[-1 -2],[-2 -2],-4,0,1}
                counts = 5*ones(1,numel(interfaces{1})+1);
                testCase.verifyError(@() IMCompositeVerticalGrid.bandwidth(background,interfaces=interfaces{1},nPoints=counts),"IMCompositeVerticalGrid:InvalidInterfaces");
            end
            testCase.verifyError(@() IMCompositeVerticalGrid.bandwidth(background,interfaces=-2,nPoints=[7 5 5]),"IMCompositeVerticalGrid:InvalidPointCounts");
        end
    end
end
