classdef IMCompositeLobattoCalculus
    % Differentiate, interpolate and integrate on adjacent Lobatto grids.
    %
    % Supply one row per quadrature point, including both copies of each
    % interface. Nodal derivatives retain both limits. For a query at an
    % interface, select the deeper element with `side="lower"` or the
    % shallower element with `side="upper"`.
    %
    % ```matlab
    % calc = grid.calculus;
    % Fz = calc.differentiate(F);
    % below = calc.differentiateAt(F,grid.interfaces,side="lower");
    % ```
    %
    % - Topic: Apply vertical calculus
    % - Declaration: classdef IMCompositeLobattoCalculus

    properties (Access = private)
        elements
        elementRows
        edges
        interfaceTolerance
        nPoints
    end

    methods (Access = ?IMCompositeVerticalGrid)
        function self = IMCompositeLobattoCalculus(grid)
            self.elements = grid.elements;
            self.elementRows = grid.elementRows;
            self.edges = [grid.zDomain(1) grid.interfaces grid.zDomain(2)];
            % A detected crossing may differ from its nominal depth by
            % roundoff. Never merge neighboring quadrature nodes.
            self.interfaceTolerance = min(128*eps(max(abs(self.edges))),min(diff(grid.zUnique))/4);
            self.nPoints = grid.nPoints;
        end
    end

    methods
        function values = differentiate(self,samples)
            % Differentiate each column with the element's own physical Jacobian.
            %
            % - Topic: Apply vertical calculus
            % - Declaration: values = calculus.differentiate(samples)
            % - Parameter samples: real or complex columns on the quadrature rows
            % - Returns values: physical depth derivatives on the same rows
            arguments (Input)
                self (1,1) IMCompositeLobattoCalculus
                samples (:,:) double {mustBeFinite}
            end
            arguments (Output)
                values (:,:) double
            end
            self.validateSamples(samples);
            values = zeros(size(samples),"like",samples);
            for e = 1:numel(self.elements)
                rows = self.elementRows{e};
                values(rows,:) = self.elements(e).calculus.differentiate(samples(rows,:));
            end
        end

        function values = differentiateAt(self,samples,zQuery,options)
            % Evaluate the physical derivative at specified depths.
            %
            % Interpolate the polynomial derivative in the element coordinate
            % $$x$$ before multiplying by $$q(z)=dx/dz$$ at the query depth.
            %
            % - Topic: Apply vertical calculus
            % - Declaration: values = calculus.differentiateAt(samples,zQuery,options)
            % - Parameter samples: real or complex columns on the quadrature rows
            % - Parameter zQuery: physical depths in meters
            % - Parameter options.side: "lower" or "upper", required at interfaces
            % - Returns values: one row per query depth and one column per profile
            arguments (Input)
                self (1,1) IMCompositeLobattoCalculus
                samples (:,:) double {mustBeFinite}
                zQuery double {mustBeReal,mustBeFinite}
                options.side (1,1) string {mustBeMember(options.side,["","lower","upper"])} = ""
            end
            arguments (Output)
                values (:,:) double
            end
            values = self.evaluateDerivative(samples,zQuery(:),options.side,"values");
        end

        function values = interpolateDerivative(self,derivatives,zQuery,options)
            % Interpolate already differentiated profiles element by element.
            %
            % Each element interpolates the native derivative and applies
            % its own physical Jacobian at the requested depths.
            %
            % - Topic: Apply vertical calculus
            % - Declaration: values = calculus.interpolateDerivative(derivatives,zQuery,options)
            % - Parameter derivatives: physical derivatives on all quadrature rows
            % - Parameter zQuery: query depths in meters
            % - Parameter options.side: "lower" or "upper", required at interfaces
            % - Returns values: physical derivatives with one row per query depth
            arguments (Input)
                self (1,1) IMCompositeLobattoCalculus
                derivatives (:,:) double {mustBeFinite}
                zQuery double {mustBeReal,mustBeFinite}
                options.side (1,1) string {mustBeMember(options.side,["","lower","upper"])} = ""
            end
            arguments (Output)
                values (:,:) double
            end
            values = self.evaluateDerivative(derivatives,zQuery(:),options.side,"derivatives");
        end

        function P = interpolationMatrix(self,zQuery,options)
            % Map quadrature samples to values at specified depths.
            %
            % The two rows at an interface may hold different values for
            % discontinuous quantities. Choose which row to use explicitly.
            %
            % - Topic: Apply vertical calculus
            % - Declaration: P = calculus.interpolationMatrix(zQuery,options)
            % - Parameter zQuery: physical depths in meters
            % - Parameter options.side: "lower" or "upper", required at interfaces
            % - Returns P: matrix with one row per query and one column per quadrature row
            arguments (Input)
                self (1,1) IMCompositeLobattoCalculus
                zQuery double {mustBeReal,mustBeFinite}
                options.side (1,1) string {mustBeMember(options.side,["","lower","upper"])} = ""
            end
            arguments (Output)
                P (:,:) double
            end
            zQuery = zQuery(:);
            [element,zQuery] = self.queryElements(zQuery,options.side);
            P = zeros(numel(zQuery),self.nPoints);
            for e = 1:numel(self.elements)
                use = element == e;
                if ~any(use), continue; end
                P(use,self.elementRows{e}) = self.elements(e).calculus.interpolationMatrix(zQuery(use));
            end
        end

        function primitive = integrateFromBottom(self,samples)
            % Integrate each profile from the bottom of the full column.
            %
            % Each element integrates its own native interpolant of $$F/q$$.
            % The accumulated integral at its upper endpoint supplies the
            % starting value for the next element.
            %
            % - Topic: Apply vertical calculus
            % - Declaration: primitive = calculus.integrateFromBottom(samples)
            % - Parameter samples: real or complex columns on the quadrature rows
            % - Returns primitive: continuous integral with each full polynomial retained
            arguments (Input)
                self (1,1) IMCompositeLobattoCalculus
                samples (:,:) double {mustBeFinite}
            end
            arguments (Output)
                primitive (1,1) IMCompositeLobattoPrimitive
            end
            self.validateSamples(samples);
            parts = cell(size(self.elements));
            for e = 1:numel(self.elements)
                rows = self.elementRows{e};
                parts{e} = self.elements(e).calculus.integrateFromBottom(samples(rows,:));
            end
            primitive = IMCompositeLobattoPrimitive(self,parts);
        end
    end

    methods (Hidden)
        function [atJoin,index] = matchInterfaces(self,z)
            % Use the same interface selection for fields and coefficients.
            [atJoin,index] = ismembertol(z,self.edges(2:end-1),self.interfaceTolerance,DataScale=1);
        end
    end

    methods (Access = ?IMCompositeLobattoPrimitive)
        function [element,z] = queryElements(self,z,side)
            if any(z < self.edges(1) | z > self.edges(end))
                error("IMCompositeLobattoCalculus:OutsideDomain","Query depths must lie within the column.");
            end
            [atJoin,index] = self.matchInterfaces(z);
            if any(atJoin)
                if side == ""
                    error("IMCompositeLobattoCalculus:AmbiguousInterface","Choose side=""lower"" or side=""upper"" for a query on an interface.");
                end
                z(atJoin) = self.edges(index(atJoin)+1);
            end
            if side == "lower"
                element = discretize(z,self.edges,IncludedEdge="right");
            else
                element = discretize(z,self.edges);
            end
        end
    end

    methods (Access = private)
        function values = evaluateDerivative(self,samples,z,side,source)
            self.validateSamples(samples);
            [element,z] = self.queryElements(z,side);
            values = zeros(numel(z),size(samples,2),"like",samples);
            for e = 1:numel(self.elements)
                use = element == e;
                if ~any(use), continue; end
                calc = self.elements(e).calculus;
                physical = samples(self.elementRows{e},:);
                if source == "values"
                    physical = calc.differentiate(physical);
                end
                values(use,:) = calc.interpolateDerivative(physical,z(use));
            end
        end

        function validateSamples(self,samples)
            if size(samples,1) ~= self.nPoints
                error("IMCompositeLobattoCalculus:InvalidSamples","Supply one sample row per quadrature point, including both rows at each interface.");
            end
        end
    end
end
