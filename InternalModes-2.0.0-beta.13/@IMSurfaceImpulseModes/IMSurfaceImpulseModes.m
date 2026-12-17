classdef IMSurfaceImpulseModes
    % Rank vertical current profiles by the response to a surface impulse.
    %
    % For constant positive diffusivity K, these profiles maximize the
    % depth-integrated squared velocity captured over all time after a unit
    % kinematic impulse. The constant current never decays and is returned
    % separately. The decaying profiles have zero depth mean and unit
    % continuous depth RMS. Their shapes in fractional depth are independent
    % of K and of the grid used to sample them.
    %
    % ```matlab
    % grid = IMVerticalGrid.physicalDepth([-4000 0],513);
    % impulse = IMSurfaceImpulseModes(grid,nModes=4);
    % space = IMGalerkinSpace(grid,[impulse.constant impulse.F(grid.z)]);
    % ```
    %
    % - Topic: Create impulse modes
    % - Topic: Inspect the response
    % - Topic: Evaluate profiles
    % - Declaration: classdef IMSurfaceImpulseModes

    properties (SetAccess = private)
        % Mapped Lobatto grid used for sampling and resolution checks.
        % - Topic: Inspect the response
        grid

        % Number of retained decaying profiles, excluding the constant.
        % - Topic: Inspect the response
        nModes (1,1) double

        % Continuous unit depth RMS for each profile.
        % - Topic: Inspect the response
        normalization (1,1) string = "rmsF"

        % Unit depth-independent profile sampled on the grid.
        % - Topic: Inspect the response
        constant (:,1) double

        % Continuously normalized profiles in grid rows and response order.
        % - Topic: Inspect the response
        sampledProfiles (:,:) double

        % Dimensionless response eigenvalues $$\widehat\lambda_j=K\lambda_j/D$$.
        %
        % These decrease with rank. Multiply by D/K to obtain the
        % time-integrated, depth-integrated squared response to a unit
        % impulse captured by each profile.
        % - Topic: Inspect the response
        responseEigenvalues (1,:) double

        % Surface shear lengths $$K\lambda_j=D\widehat\lambda_j$$ in meters.
        % - Topic: Inspect the response
        shearLengths (1,:) double

        % Cumulative fraction of the decaying response captured at each count.
        %
        % The full dimensionless trace is $$\sum_{n\ge1}1/(\pi n)^2=1/6$$.
        % - Topic: Inspect the response
        capturedFraction (1,:) double

        % Independent checks of the continuous spectrum and its sampling.
        %
        % `spectrum` records expansion refinement, normalization and surface
        % condition errors. `sampling` reports mean, Gram and surface shear
        % errors on the supplied grid before any discrete orthonormalization.
        % Inspect `sampling.status` before using the samples to resolve shear.
        % - Topic: Inspect the response
        diagnostics (1,1) struct
    end

    properties (Access = private)
        series
    end

    methods
        function self = IMSurfaceImpulseModes(grid,options)
            % Compute the leading profiles and assess the supplied grid.
            %
            % An unresolved spectrum raises an error. Insufficient sampling
            % leaves the continuous profiles available for use on a finer grid.
            %
            % - Topic: Create impulse modes
            % - Declaration: impulse = IMSurfaceImpulseModes(grid,nModes=n,options)
            % - Parameter grid: IMVerticalGrid with mapped Lobatto calculus
            % - Parameter options.nModes: required nonnegative integer count
            % - Parameter options.samplingTolerance: tolerance for sampled mean, Gram and relative surface shear errors, default 0.01
            % - Returns self: ranked profiles, their response spectrum and resolution diagnostics
            arguments (Input)
                grid (1,1) IMVerticalGrid
                options.nModes (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
                options.samplingTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 0.01
            end
            if ~isfield(options,"nModes")
                error("IMSurfaceImpulseModes:MissingModeCount","Specify nModes as the number of decaying profiles to retain.");
            end
            if isempty(grid.calculus)
                error("IMSurfaceImpulseModes:MissingCalculus","Supply a mapped Lobatto grid with calculus to assess the sampled surface shear.");
            end
            self.grid = grid;
            self.nModes = options.nModes;
            self.constant = ones(grid.nPoints,1);
            [self.series,spectrum] = IMSurfaceImpulseModes.computeImpulseSpectrum(self.nModes);
            self.responseEigenvalues = self.series.eigenvalues;
            self.shearLengths = grid.D*self.responseEigenvalues;
            self.capturedFraction = 6*cumsum(self.responseEigenvalues);

            x = (grid.zDomain(2)-grid.z)/grid.D;
            self.sampledProfiles = IMSurfaceImpulseModes.evaluateSeries(self.series,x,0);
            sampling = self.assessSampling(options.samplingTolerance);
            self.diagnostics = struct(spectrum=spectrum,sampling=sampling);
        end

        function values = F(self,z,options)
            % Evaluate the continuous profiles or their physical slopes.
            %
            % The surface derivative is the interior limit of the summed
            % diffusion response. For a discrete Galerkin calculation use
            % the grid derivative of the orthonormalized trial profiles.
            %
            % - Topic: Evaluate profiles
            % - Declaration: values = impulse.F(z,options)
            % - Parameter z: depths within the grid domain, in meters
            % - Parameter options.derivativeOrder: zero for values or one for physical depth derivatives
            % - Returns values: one row per depth and one column per decaying profile
            arguments (Input)
                self (1,1) IMSurfaceImpulseModes
                z (:,1) double {mustBeReal,mustBeFinite}
                options.derivativeOrder (1,1) double {mustBeMember(options.derivativeOrder,[0 1])} = 0
            end
            arguments (Output)
                values (:,:) double
            end
            if options.derivativeOrder == 0 && isequal(z,self.grid.z)
                values = self.sampledProfiles;
                return
            end
            domain = self.grid.zDomain;
            if any(z < domain(1) | z > domain(2))
                error("IMSurfaceImpulseModes:OutsideDomain","Query depths must lie within the grid domain.");
            end
            x = (domain(2)-z)/self.grid.D;
            values = IMSurfaceImpulseModes.evaluateSeries(self.series,x,options.derivativeOrder);
            if options.derivativeOrder == 1
                values = values/self.grid.D;
            end
        end
    end

    methods (Access = private)
        function info = assessSampling(self,tolerance)
            profiles = self.sampledProfiles;
            m = self.grid.weights/self.grid.D;
            means = m.'*profiles;
            gramError = norm(profiles'*(m.*profiles)-eye(self.nModes),2);
            if self.nModes == 0
                shearError = zeros(1,0);
            else
                slopes = self.grid.calculus.differentiate(profiles);
                shearError = abs(self.shearLengths.*slopes(end,:)./profiles(end,:)-1);
            end
            status = "resolved";
            if self.nModes >= self.grid.nPoints || gramError > tolerance || ...
                    any(abs(means) > tolerance | shearError > tolerance | ~isfinite(shearError))
                status = "underresolved";
            end
            info = struct(status=status,tolerance=tolerance,mean=means,gramError=gramError,surfaceShearError=shearError);
        end
    end

    methods (Static, Access = private)
        [series,info] = computeImpulseSpectrum(nModes)
        values = evaluateSeries(series,x,derivativeOrder)
    end
end
