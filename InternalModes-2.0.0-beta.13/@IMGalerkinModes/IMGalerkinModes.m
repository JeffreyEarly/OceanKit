classdef (Abstract) IMGalerkinModes
    % Evaluate vertical profiles in a finite Galerkin space.
    %
    % Each column of coefficients multiplies the orthonormal profiles P.
    % The weak equations can hold to machine precision while pointwise
    % errors remain large. These results are separate from IMInternalModesBasis
    % because its pointwise differential identities need not hold here.
    % Compare profiles and shear under independent grid and space refinement.
    %
    % - Topic: Inspect Galerkin modes
    % - Topic: Evaluate Galerkin modes
    % - Declaration: classdef (Abstract) IMGalerkinModes

    properties (SetAccess = protected)
        % Trial space with the original grid and vertical calculus.
        % - Topic: Inspect Galerkin modes
        space

        % Descriptor passed to the Galerkin solver.
        % - Topic: Inspect Galerkin modes
        problem

        % Normalized columns C in the orthonormal trial coordinates, F = P*C.
        % - Topic: Inspect Galerkin modes
        coefficients

        % Active physical normalization shared by F and G.
        % - Topic: Inspect Galerkin modes
        normalization

        % Signed equivalent depths in meters, empty for a boundary response.
        % - Topic: Inspect Galerkin modes
        h = []

        % Signed inverse depths in inverse meters, empty for a boundary response.
        % - Topic: Inspect Galerkin modes
        inverseDepth = []

        % Branch names, indices and labels for the retained eigenvectors.
        % - Topic: Inspect Galerkin modes
        modeInfo = table()

        % Physical F and G traces in rows [bottom, surface], one column per mode.
        %
        % Geostrophic results also give B, the bottom G and surface G-F.
        % - Topic: Inspect Galerkin modes
        boundaryTraces

        % Weak residuals and numerical checks on this finite space.
        %
        % weakResidual is the normwise relative backward error per column.
        % weakResidualAbsolute is the unscaled residual norm in trial coordinates.
        % Eigenproblems also report the spectral norm of the Gram error.
        % - Topic: Inspect Galerkin modes
        diagnostics
    end

    properties (Dependent, SetAccess = private)
        % Number of profile columns.
        % - Topic: Inspect Galerkin modes
        nColumns

        % Inverse depths in the v2 eigenvalue convention.
        % - Topic: Inspect Galerkin modes
        eigenvalues
    end

    methods
        function n = get.nColumns(self)
            n = size(self.coefficients,2);
        end

        function values = get.eigenvalues(self)
            values = self.inverseDepth;
        end

        function values = F(self,z)
            % Evaluate F using the trial interpolant.
            %
            % Both elements share the same F at an interior interface.
            %
            % - Topic: Evaluate Galerkin modes
            % - Declaration: values = modes.F(z)
            % - Parameter z: physical depths in the grid domain
            % - Returns values: depth-by-mode values
            arguments (Input)
                self (1,1) IMGalerkinModes
                z (:,1) double {mustBeReal,mustBeFinite}
            end
            arguments (Output)
                values (:,:) double
            end
            grid = self.space.grid;
            values = self.space.P*self.coefficients;
            if isequal(z,grid.z), return; end
            if isa(grid,"IMCompositeVerticalGrid")
                values = grid.calculus.interpolationMatrix(z,side="upper")*values;
            else
                values = grid.calculus.interpolationMatrix(z)*values;
            end
        end

        function values = Fz(self,z,options)
            % Differentiate the represented F profile in physical depth.
            %
            % On the full grid, retain both interface rows. For a separate
            % query at an interface, choose the deeper element with
            % `side="lower"` or the shallower element with `side="upper"`.
            %
            % - Topic: Evaluate Galerkin modes
            % - Declaration: values = modes.Fz(z,options)
            % - Parameter z: physical depths in the grid domain
            % - Parameter options.side: "lower" or "upper" for a one-sided interface query
            % - Returns values: depth-by-mode shear
            arguments (Input)
                self (1,1) IMGalerkinModes
                z (:,1) double {mustBeReal,mustBeFinite}
                options.side (1,1) string {mustBeMember(options.side,["","lower","upper"])} = ""
            end
            arguments (Output)
                values (:,:) double
            end
            values = self.evaluateDerivative(self.space.Pz*self.coefficients,z,options.side);
        end
    end

    methods (Access = protected)
        function self = IMGalerkinModes(space,problem,C,diagnostics)
            self.space = space;
            self.problem = problem;
            self.coefficients = C;
            self.diagnostics = diagnostics;
        end

        function values = evaluateDerivative(self,values,z,side)
            grid = self.space.grid;
            if isequal(z,grid.z), return; end
            if isa(grid,"IMCompositeVerticalGrid")
                values = grid.calculus.interpolateDerivative(values,z,side=side);
            else
                values = grid.calculus.interpolateDerivative(values,z);
            end
        end
    end
end
