classdef IMCompositeLobattoPrimitive
    % Evaluate a continuous bottom integral across mapped Lobatto elements.
    %
    % A local primitive can have one more degree than its integrand. The
    % original local series and a constant offset per element preserve
    % that degree during off-grid evaluation and differentiation.
    %
    % ```matlab
    % primitive = grid.calculus.integrateFromBottom(F);
    % atNodes = primitive.values;
    % recovered = primitive.differentiate();
    % ```
    %
    % - Topic: Evaluate the integral
    % - Declaration: classdef IMCompositeLobattoPrimitive

    properties (Dependent, SetAccess = private)
        % Integral on the quadrature rows with matching values at each interface.
        % - Topic: Evaluate the integral
        values
    end

    properties (Access = private)
        calculus
        parts
        offsets
    end

    methods (Access = ?IMCompositeLobattoCalculus)
        function self = IMCompositeLobattoPrimitive(calculus,parts)
            self.calculus = calculus;
            self.parts = parts;
            first = parts{1}.coefficients;
            offsets = zeros(numel(parts),size(first,2),"like",first);
            for e = 2:numel(parts)
                % Use the unscaled integral, including the endpoint on the
                % previous element, even when its quadrature was normalized.
                local = parts{e-1}.values;
                offsets(e,:) = offsets(e-1,:)+local(end,:);
            end
            self.offsets = offsets;
        end
    end

    methods
        function values = get.values(self)
            blocks = cell(size(self.parts));
            for e = 1:numel(self.parts)
                blocks{e} = self.offsets(e,:)+self.parts{e}.values;
            end
            values = vertcat(blocks{:});
        end

        function values = evaluate(self,zQuery)
            % Evaluate the continuous integral at depths in the column.
            %
            % - Topic: Evaluate the integral
            % - Declaration: values = primitive.evaluate(zQuery)
            % - Parameter zQuery: physical depths in meters, including interfaces
            % - Returns values: one row per query depth and one column per integrand
            arguments (Input)
                self (1,1) IMCompositeLobattoPrimitive
                zQuery double {mustBeReal,mustBeFinite}
            end
            arguments (Output)
                values (:,:) double
            end
            zQuery = zQuery(:);
            [element,zQuery] = self.calculus.queryElements(zQuery,"upper");
            values = zeros(numel(zQuery),size(self.offsets,2),"like",self.offsets);
            for e = 1:numel(self.parts)
                use = element == e;
                if ~any(use), continue; end
                values(use,:) = self.offsets(e,:)+self.parts{e}.evaluate(zQuery(use));
            end
        end

        function values = differentiate(self)
            % Recover the physical integrand from each full local series.
            %
            % - Topic: Evaluate the integral
            % - Declaration: values = primitive.differentiate()
            % - Returns values: original integrand columns on the quadrature rows
            arguments (Output)
                values (:,:) double
            end
            blocks = cell(size(self.parts));
            for e = 1:numel(self.parts)
                blocks{e} = self.parts{e}.differentiate();
            end
            values = vertcat(blocks{:});
        end
    end
end
