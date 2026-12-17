classdef IMCompositeVerticalGrid
    % Join mapped Lobatto grids in order from bottom to surface.
    %
    % Each interface has one physical depth and two quadrature rows. For a
    % continuous field sampled on `zUnique`, use `F = values(valueIndex,:)`
    % to populate both rows. Each element retains its own derivative and
    % quadrature weight there.
    %
    % ```matlab
    % lower = IMVerticalGrid.physicalDepth([-1000 -50],65);
    % upper = IMVerticalGrid.physicalDepth([-50 0],17);
    % grid = IMCompositeVerticalGrid([lower upper]);
    % ```
    %
    % - Topic: Create a composite grid
    % - Topic: Inspect a composite grid
    % - Topic: Integrate a field
    % - Declaration: classdef IMCompositeVerticalGrid

    properties (SetAccess = private)
        % Adjacent IMVerticalGrid objects in bottom-to-surface order.
        % - Topic: Inspect a composite grid
        elements

        % Interior element boundaries in meters, in increasing order.
        % - Topic: Inspect a composite grid
        interfaces

        % Row indices for each element, including both of its endpoints.
        % - Topic: Inspect a composite grid
        elementRows

        % Physical depths in meters with two rows at each interface.
        % - Topic: Inspect a composite grid
        z

        % Positive quadrature weights in meters, one per row of z.
        % - Topic: Inspect a composite grid
        weights

        % Strictly increasing physical depths in meters.
        % - Topic: Inspect a composite grid
        zUnique

        % Column of indices satisfying zUnique(valueIndex) == z.
        % - Topic: Inspect a composite grid
        valueIndex

        % Full physical domain [bottom surface] in meters.
        % - Topic: Inspect a composite grid
        zDomain

        % Whole-column map settings and diagnostics for the bandwidth factory.
        % For manually joined grids, inspect each element's design.
        % - Topic: Inspect a composite grid
        design

        % Piecewise interpolation, differentiation and bottom integration.
        % - Topic: Inspect a composite grid
        calculus
    end

    properties (Dependent, SetAccess = private)
        % Number of quadrature rows, including both rows at every interface.
        % - Topic: Inspect a composite grid
        nPoints

        % Full column depth in meters.
        % - Topic: Inspect a composite grid
        D
    end

    methods
        function self = IMCompositeVerticalGrid(elements)
            % Compose adjoining grids with explicit Lobatto calculus.
            %
            % - Topic: Create a composite grid
            % - Declaration: grid = IMCompositeVerticalGrid(elements)
            % - Parameter elements: nonempty vector of IMVerticalGrid objects ordered from bottom to surface
            % - Returns grid: composite grid with the supplied element rules
            arguments (Input)
                elements
            end
            if ~isa(elements,"IMVerticalGrid") || isempty(elements) || ~isvector(elements)
                error("IMCompositeVerticalGrid:InvalidElements","Supply a nonempty vector of IMVerticalGrid elements.");
            end
            elements = reshape(elements,1,[]);
            rows = cell(size(elements));
            last = 0;
            for e = 1:numel(elements)
                child = elements(e);
                if isempty(child.calculus)
                    error("IMCompositeVerticalGrid:InvalidCalculus","Element %d needs a mapped Lobatto calculus.",e);
                end
                if any(child.weights <= 0)
                    error("IMCompositeVerticalGrid:InvalidWeights","Element %d must have strictly positive weights.",e);
                end
                if e > 1 && child.zDomain(1) ~= elements(e-1).zDomain(2)
                    error("IMCompositeVerticalGrid:NonAdjacentElements","Elements %d and %d must share an exact endpoint in bottom-to-surface order.",e-1,e);
                end
                rows{e} = last+(1:child.nPoints);
                last = last+child.nPoints;
            end
            self.elements = elements;
            self.elementRows = rows;
            self.z = vertcat(elements.z);
            self.weights = vertcat(elements.weights);
            self.zDomain = self.z([1 end]).';
            domains = vertcat(elements.zDomain);
            self.interfaces = domains(2:end,1).';
            [self.zUnique,~,self.valueIndex] = unique(self.z);
            self.design = struct();
            self.calculus = IMCompositeLobattoCalculus(self);
        end

        function value = get.nPoints(self)
            value = numel(self.z);
        end

        function value = get.D(self)
            value = diff(self.zDomain);
        end

        function value = integrate(self,values)
            % Apply the element quadrature weights along the first dimension.
            %
            % The two rows at each interface contribute independently.
            %
            % - Topic: Integrate a field
            % - Declaration: value = grid.integrate(values)
            % - Parameter values: samples with one row per quadrature point
            % - Returns value: full-column integrals with a singleton first dimension
            arguments (Input)
                self (1,1) IMCompositeVerticalGrid
                values double
            end
            arguments (Output)
                value double
            end
            if size(values,1) ~= self.nPoints
                error("IMCompositeVerticalGrid:SampleMismatch","Supply one sample row per quadrature point, including both rows at each interface.");
            end
            value = reshape(self.weights.'*reshape(values,self.nPoints,[]),[1 size(values,2:ndims(values))]);
        end
    end

    methods (Static)
        grid = bandwidth(background,options)
    end
end
