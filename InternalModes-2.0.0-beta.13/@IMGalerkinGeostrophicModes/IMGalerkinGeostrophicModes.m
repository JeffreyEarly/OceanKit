classdef IMGalerkinGeostrophicModes < IMGalerkinModes
    % Evaluate Galerkin PV modes or a canonical zero-APV response.
    %
    % Use space.solveEVP for rmsF-normalized PV modes or
    % space.solveGeostrophicZeroAPVModes for a unit surface response.
    % Physical endpoint values enter the weak equation separately. Use G
    % for the physical traces and GInterior for the volume quadrature.
    %
    % - Topic: Inspect Galerkin modes
    % - Topic: Evaluate Galerkin modes
    % - Topic: Invert potential vorticity
    % - Declaration: classdef IMGalerkinGeostrophicModes < IMGalerkinModes

    properties (Access = private)
        % Physical samples used by the weak solve, including both limits.
        volumeN2
    end

    methods (Access = ?IMGalerkinSpace)
        function self = IMGalerkinGeostrophicModes(space,problem,C,r,modeInfo,diagnostics,Bs,N2)
            self@IMGalerkinModes(space,problem,C,diagnostics);
            self.volumeN2 = N2;
            F = space.P([1 end],:)*C;
            if isa(problem,"IMGeostrophicZeroAPVModes")
                self.normalization = "endpointResponse";
            else
                self.normalization = IMInternalModesNormalizationTools.default(problem);
                self.inverseDepth = r;
                self.h = 1./r;
                self.modeInfo = modeInfo;
            end
            B = [zeros(1,self.nColumns);Bs];
            self.boundaryTraces = struct(F=F,G=[B(1,:);F(2,:)+B(2,:)],B=B);
        end
    end

    methods
        function values = GInterior(self,z,options)
            % Evaluate the hydrostatic interior expression including its limits.
            %
            % Use these values at all quadrature nodes when computing
            % volume terms with $$G=-g F_z/N^2$$. On the full grid each
            % interface row uses the shear and stratification from its own
            % element. Separate queries at an interface require a side.
            %
            % - Topic: Evaluate Galerkin modes
            % - Declaration: values = modes.GInterior(z,options)
            % - Parameter z: physical depths in the grid domain
            % - Parameter options.side: "lower" or "upper" for a one-sided interface query
            % - Returns values: depth-by-mode interior displacements
            arguments (Input)
                self (1,1) IMGalerkinGeostrophicModes
                z (:,1) double {mustBeReal,mustBeFinite}
                options.side (1,1) string {mustBeMember(options.side,["","lower","upper"])} = ""
            end
            arguments (Output)
                values (:,:) double
            end
            args = namedargs2cell(options);
            shear = self.Fz(z,args{:});
            grid = self.space.grid;
            if isequal(z,grid.z)
                N2 = self.volumeN2;
            else
                N2 = self.problem.N2(z);
                if isa(grid,"IMCompositeVerticalGrid")
                    [atJoin,index] = grid.calculus.matchInterfaces(z);
                    lower = find(diff(grid.valueIndex) == 0);
                    rows = lower(index(atJoin))+(options.side == "upper");
                    N2(atJoin) = self.volumeN2(rows);
                end
                if ~isequal(size(N2),size(z)) || ~isreal(N2) || any(~isfinite(N2) | N2 <= 0)
                    error("IMGalerkinGeostrophicModes:InvalidStratification","N2 must be finite and positive at every evaluation depth.");
                end
            end
            values = -self.problem.g*shear./N2;
        end

        function values = G(self,z,options)
            % Evaluate G with the physical bottom and surface values.
            %
            % At an interior interface use the same limits as GInterior.
            %
            % - Topic: Evaluate Galerkin modes
            % - Declaration: values = modes.G(z,options)
            % - Parameter z: physical depths in the grid domain
            % - Parameter options.side: "lower" or "upper" for a one-sided interface query
            % - Returns values: depth-by-mode displacement profiles with physical traces
            arguments (Input)
                self (1,1) IMGalerkinGeostrophicModes
                z (:,1) double {mustBeReal,mustBeFinite}
                options.side (1,1) string {mustBeMember(options.side,["","lower","upper"])} = ""
            end
            arguments (Output)
                values (:,:) double
            end
            args = namedargs2cell(options);
            values = self.GInterior(z,args{:});
            for j = 1:2
                rows = z == self.space.grid.zDomain(j);
                values(rows,:) = repmat(self.boundaryTraces.G(j,:),nnz(rows),1);
            end
        end

        function mu = inversionFactors(self,k,options)
            % Return the signed factors in the modal relation q = -mu*F.
            %
            % The constant with inverse depth zero has mu = k^2.
            % The relative cancellation check follows IMGeostrophicTransform.
            %
            % - Topic: Invert potential vorticity
            % - Declaration: mu = pv.inversionFactors(k,options)
            % - Parameter k: positive horizontal wavenumber in radians per meter
            % - Parameter options.muTolerance: relative separation from zero, default sqrt(eps)
            % - Returns mu: row of signed factors in inverse square meters
            arguments (Input)
                self (1,1) IMGalerkinGeostrophicModes
                k (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
                options.muTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = sqrt(eps)
            end
            arguments (Output)
                mu (1,:) double
            end
            if isempty(self.inverseDepth)
                error("IMGalerkinGeostrophicModes:NoPV","Only PV eigenmodes have inversion factors.");
            end
            term = (self.problem.f0^2/self.problem.g)*self.inverseDepth;
            mu = k^2+term;
            if any(~isfinite(mu) | abs(mu) <= options.muTolerance*(k^2+abs(term)))
                error("IMGalerkinGeostrophicModes:NearSingularMu", ...
                    "A modal PV factor vanishes or is numerically singular. Choose another g0 for this wavenumber.");
            end
        end
    end
end
