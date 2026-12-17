classdef IMGalerkinSpace
    % Construct a depth-orthonormal vertical space on a mapped Lobatto grid.
    %
    % Use `piecewiseChebyshev` to build a continuous polynomial space
    % from a background or a grid, or supply profiles directly. Ordered QR
    % produces a basis $$P$$ satisfying $$P^* M P=I$$ with physical
    % weights $$M=\operatorname{diag}(w)/D$$. The same grid supplies the
    % derivative and bottom primitive of every orthonormal profile.
    %
    % `project` and `projectFluxDivergence` apply physical pairings.
    % Neither applies a numerical recovery correction to the quadrature.
    %
    % ```matlab
    % grid = IMVerticalGrid.physicalDepth([-1000 0],33);
    % x = (grid.z-grid.z(1))/grid.D;
    % space = IMGalerkinSpace(grid,[ones(size(x)) x x.^2]);
    % a = space.project(exp(x));
    % approximation = space.reconstruct(a);
    % ```
    %
    % - Topic: Create a Galerkin space
    % - Topic: Inspect the space
    % - Topic: Apply the space
    % - Topic: Solve vertical problems
    % - Declaration: classdef IMGalerkinSpace

    properties (SetAccess = private)
        % Bottom-to-surface quadrature grid with both rows at each interface.
        % - Topic: Inspect the space
        grid

        % Orthonormal profiles sampled in grid rows and basis columns.
        %
        % Rows 1 and end give the bottom and surface traces, respectively.
        % - Topic: Inspect the space
        P

        % Physical depth derivatives of P, retaining both one-sided shears.
        % - Topic: Inspect the space
        Pz

        % Samples of the bottom primitives $$Q(z)=D^{-1}\int_{z_b}^z P(s)\,ds$$.
        %
        % The first row vanishes. The last row is the surface trace of
        % the retained primitive, including the unscaled mapped Jacobian.
        % - Topic: Inspect the space
        Q

        % Full bottom primitive of P/D, including all element offsets.
        %
        % Use `primitive.differentiate()` to recover $$P/D$$ with the
        % highest Chebyshev degree intact.
        % - Topic: Inspect the space
        primitive

        % Upper triangular matrix T satisfying `profiles = P*T`.
        %
        % Multiplying input coefficients by T gives the coefficients in P.
        % - Topic: Inspect the space
        changeOfBasis

        % Rank, conditioning and errors of the discrete construction.
        %
        % `columnRMS` gives the input norms. `rank`, `rankTolerance`,
        % `singularValues` and `conditionNumber` refer to the weighted
        % input after column normalization. `orthogonalityError` is the
        % spectral norm of $$P^*MP-I$$. `surfaceTraceError` measures the
        % largest difference between the surface primitive and the
        % normalized quadrature mean of a column of P.
        % The piecewise factory also records `interfaces`, `degree`,
        % `quadraturePoints`, `smoothingLength` and the grid design.
        % - Topic: Inspect the space
        diagnostics
    end

    properties (Dependent, SetAccess = private)
        % Dimension of the supplied span.
        % - Topic: Inspect the space
        nModes
    end

    methods
        function self = IMGalerkinSpace(grid,profiles,options)
            % Orthonormalize sampled profiles in the depth-mean inner product.
            %
            % Input order is preserved. Supply a column of ones first to
            % isolate the constant direction. A deficient input raises an
            % error identifying the numerical rank. No profiles are dropped.
            % On a composite grid, supply identical values on the two
            % interface rows. Only the QR combines their weights.
            %
            % - Topic: Create a Galerkin space
            % - Declaration: space = IMGalerkinSpace(grid,profiles,options)
            % - Parameter grid: IMVerticalGrid or IMCompositeVerticalGrid with calculus and positive weights
            % - Parameter profiles: one real or complex column per direction and one row per quadrature point
            % - Parameter options.rankTolerance: relative singular value cutoff after scaling, default 1e-12
            % - Returns self: orthonormal space with derivatives, primitives and diagnostics
            arguments (Input)
                grid (1,1) {mustBeA(grid,["IMVerticalGrid","IMCompositeVerticalGrid"])}
                profiles (:,:) double {mustBeFinite}
                options.rankTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeLessThan(options.rankTolerance,1)} = 1e-12
            end
            if isempty(grid.calculus)
                error("IMGalerkinSpace:MissingCalculus","Supply a mapped Lobatto grid with calculus to differentiate and integrate the profiles.");
            end
            m = grid.weights/grid.D;
            if any(m <= 0)
                error("IMGalerkinSpace:InvalidWeights","The depth-mean weights must be strictly positive at every grid point.");
            end
            if size(profiles,1) ~= grid.nPoints || isempty(profiles)
                error("IMGalerkinSpace:InvalidProfiles","Supply at least one profile with one row per grid point.");
            end
            if isa(grid,"IMCompositeVerticalGrid")
                % A shared value carries the sum of the two endpoint masses.
                % Expand after QR so both copies are identical bit for bit.
                first = [true; diff(grid.valueIndex) ~= 0];
                repeated = find(~first);
                if ~isequal(profiles(repeated,:),profiles(repeated-1,:))
                    error("IMGalerkinSpace:DiscontinuousProfiles","Supply identical profile values on both rows of each interface.");
                end
                mass = accumarray(grid.valueIndex,m);
                [values,T,info] = IMGalerkinSpace.orthonormalize(profiles(first,:),mass,options.rankTolerance);
                P = values(grid.valueIndex,:);
            else
                [P,T,info] = IMGalerkinSpace.orthonormalize(profiles,m,options.rankTolerance);
            end
            self.grid = grid;
            self.P = P;
            self.changeOfBasis = T;
            self.Pz = grid.calculus.differentiate(P);
            if all(P(:,1) == P(1,1))
                self.Pz(:,1) = 0;
            end
            self.primitive = grid.calculus.integrateFromBottom(P/grid.D);
            self.Q = self.primitive.values;
            info.surfaceTraceError = norm(self.Q(end,:)-m.'*P,inf);
            self.diagnostics = info;
        end

        function count = get.nModes(self)
            count = size(self.P,2);
        end

        function a = project(self,values)
            % Apply the depth-mean pairing $$a=P^* M v$$.
            %
            % - Topic: Apply the space
            % - Declaration: a = space.project(values)
            % - Parameter values: real or complex fields with one row per grid point
            % - Returns a: orthonormal coefficients with one column per field
            arguments (Input)
                self (1,1) IMGalerkinSpace
                values (:,:) double {mustBeFinite}
            end
            arguments (Output)
                a (:,:) double
            end
            if size(values,1) ~= self.grid.nPoints
                error("IMGalerkinSpace:SampleMismatch","Supply one row of values per grid point.");
            end
            a = self.P'*((self.grid.weights/self.grid.D).*values);
        end

        function values = reconstruct(self,a)
            % Synthesize sampled fields from orthonormal coefficients.
            %
            % - Topic: Apply the space
            % - Declaration: values = space.reconstruct(a)
            % - Parameter a: real or complex coefficients with one row per basis function
            % - Returns values: sampled columns $$P a$$ in increasing depth order
            arguments (Input)
                self (1,1) IMGalerkinSpace
                a (:,:) double {mustBeFinite}
            end
            arguments (Output)
                values (:,:) double
            end
            if size(a,1) ~= self.nModes
                error("IMGalerkinSpace:CoefficientMismatch","Supply one coefficient row per basis function.");
            end
            values = self.P*a;
        end

        function b = projectFluxDivergence(self,J,options)
            % Test the vertical flux divergence by integration by parts.
            %
            % For fluxes positive in the direction of increasing z,
            % $$b = (P(z_s)^* J_s - P(z_b)^* J_b)/D - P_z^* M J.$$
            % The volume pairing uses every sample of J. Supply both
            % boundary fluxes independently, including explicit zeros.
            %
            % - Topic: Apply the space
            % - Declaration: b = space.projectFluxDivergence(J,surfaceFlux=Js,bottomFlux=Jb)
            % - Parameter J: real or complex flux columns with one row per grid point
            % - Parameter options.surfaceFlux: scalar or one row of surface fluxes, one per column
            % - Parameter options.bottomFlux: scalar or one row of bottom fluxes, one per column
            % - Returns b: one column of weak coefficients per flux
            arguments (Input)
                self (1,1) IMGalerkinSpace
                J (:,:) double {mustBeFinite}
                options.surfaceFlux (:,:) double {mustBeFinite}
                options.bottomFlux (:,:) double {mustBeFinite}
            end
            arguments (Output)
                b (:,:) double
            end
            if size(J,1) ~= self.grid.nPoints
                error("IMGalerkinSpace:SampleMismatch","Supply one row of flux samples per grid point.");
            end
            if ~isfield(options,"surfaceFlux") || ~isfield(options,"bottomFlux")
                error("IMGalerkinSpace:MissingBoundaryFlux","Specify both surfaceFlux and bottomFlux. Use zero for a closed boundary.");
            end
            Js = options.surfaceFlux;
            Jb = options.bottomFlux;
            shape = [1 size(J,2)];
            if (~isscalar(Js) && ~isequal(size(Js),shape)) || (~isscalar(Jb) && ~isequal(size(Jb),shape))
                error("IMGalerkinSpace:BoundaryFluxMismatch","Each boundary flux must be a scalar or a row with one value per flux column.");
            end
            D = self.grid.D;
            boundary = (self.P(end,:)'*Js - self.P(1,:)'*Jb)/D;
            b = boundary - self.Pz'*((self.grid.weights/D).*J);
        end
    end

    methods
        modes = solveEVP(self,evp)
        modes = solveGeostrophicZeroAPVModes(self,problem)
    end

    methods (Static)
        space = piecewiseChebyshev(source,options)
    end

    methods (Access = private)
        N2 = stratification(self,problem)
        modes = solveWaves(self,evp,N2)
        modes = solvePV(self,evp,N2)
    end

    methods (Static, Access = private)
        [interfaces,weakSurface] = detectInterfaces(background,breakpoints)
        profiles = chebyshevProfiles(grid,degree)
        [P,T,info] = orthonormalize(profiles,m,rankTolerance)
        C = orientModes(C,F,G,inwardSlope)
    end
end
