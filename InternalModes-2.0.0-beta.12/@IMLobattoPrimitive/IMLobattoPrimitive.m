classdef IMLobattoPrimitive
    % Evaluate a bottom-referenced integral on a mapped Lobatto grid.
    %
    % For N sample rows, the integral can contain a degree-N term.
    % The full series preserves it when evaluating between nodes or
    % differentiating back to the physical integrand.
    %
    % ```matlab
    % primitive = grid.calculus.integrateFromBottom(values);
    % integralOnGrid = primitive.values;
    % recovered = primitive.differentiate();
    % ```
    %
    % - Topic: Evaluate the integral
    % - Declaration: classdef IMLobattoPrimitive

    properties (SetAccess = private)
        % Chebyshev coefficients on the native interval scaled to [-1,1].
        % Each column has N+1 entries ordered by increasing degree.
        % - Topic: Evaluate the integral
        coefficients
    end

    properties (Dependent, SetAccess = private)
        % Integral samples on the original N nodes in increasing depth order.
        % - Topic: Evaluate the integral
        values
    end

    properties (Access = private)
        calculus
    end

    methods (Access = ?IMLobattoCalculus)
        function self = IMLobattoPrimitive(calculus,coefficients)
            self.calculus = calculus;
            self.coefficients = coefficients;
        end
    end

    methods
        function values = get.values(self)
            % T_N agrees with T_{N-2} at the N Lobatto nodes only.
            n = numel(self.calculus.nativeCoordinate);
            values = chebcoeffs2chebvals(chebtech2.alias(self.coefficients,n));
            values(1,:) = 0;
        end

        function values = evaluate(self,zQuery)
            % Return the full integral at depths in the grid domain.
            %
            % - Topic: Evaluate the integral
            % - Declaration: values = primitive.evaluate(zQuery)
            % - Parameter zQuery: query depths in meters
            % - Returns values: one row per depth and one column per integrand
            arguments (Input)
                self (1,1) IMLobattoPrimitive
                zQuery double {mustBeReal,mustBeFinite}
            end
            arguments (Output)
                values (:,:) double
            end
            x = self.calculus.coordinateAtDepth(zQuery(:));
            domain = self.calculus.nativeCoordinate([1 end]);
            t = 2*(x-domain(1))/diff(domain)-1;
            values = chebtech.clenshaw(t,self.coefficients);
            values(x == domain(1),:) = 0;
        end

        function values = differentiate(self)
            % Recover the physical integrand by differentiating the full series.
            %
            % - Topic: Evaluate the integral
            % - Declaration: values = primitive.differentiate()
            % - Returns values: physical integrand columns on the original grid
            values = self.calculus.differentiateSeries(self.coefficients);
        end
    end
end
