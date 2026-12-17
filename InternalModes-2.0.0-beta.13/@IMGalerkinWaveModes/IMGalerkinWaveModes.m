classdef IMGalerkinWaveModes < IMGalerkinModes
    % Inspect a complete fixed-wavenumber Galerkin wave solution.
    %
    % Use space.solveEVP with a waveModesAtWavenumber problem. Each
    % waveEnergy-normalized column gives one profile for both frequency
    % signs. The signed depth h determines the branch even if the frequency
    % rounds to the inertial frequency. A branch label describes the reduced
    % problem and does not establish convergence of a continuous eigenmode.
    %
    % - Topic: Inspect Galerkin modes
    % - Topic: Evaluate Galerkin modes
    % - Declaration: classdef IMGalerkinWaveModes < IMGalerkinModes

    properties (SetAccess = private)
        % Positive angular frequencies in radians per second.
        % - Topic: Inspect Galerkin modes
        frequency
    end

    methods (Access = ?IMGalerkinSpace)
        function self = IMGalerkinWaveModes(space,evp,C,h,frequency,modeInfo,diagnostics)
            self@IMGalerkinModes(space,evp,C,diagnostics);
            self.normalization = IMInternalModesNormalizationTools.default(evp);
            self.h = h;
            self.inverseDepth = 1./h;
            self.modeInfo = modeInfo;
            self.frequency = frequency;
            self.boundaryTraces = struct(F=space.P([1 end],:)*C,G=space.Q([1 end],:)*C);
        end
    end

    methods
        function values = G(self,z)
            % Evaluate the full bottom primitive, including its highest degree.
            %
            % - Topic: Evaluate Galerkin modes
            % - Declaration: values = waves.G(z)
            % - Parameter z: physical depths in the grid domain
            % - Returns values: depth-by-mode displacement profiles
            arguments (Input)
                self (1,1) IMGalerkinWaveModes
                z (:,1) double {mustBeReal,mustBeFinite}
            end
            arguments (Output)
                values (:,:) double
            end
            if isequal(z,self.space.grid.z)
                values = self.space.Q*self.coefficients;
            else
                values = self.space.primitive.evaluate(z)*self.coefficients;
            end
        end

        function values = Gz(self,z)
            % Evaluate the derivative of the full primitive.
            %
            % This gives F/D on the grid, including at a shared interface.
            % Between nodes each element integrates the interpolant of F
            % divided by its own map metric.
            %
            % - Topic: Evaluate Galerkin modes
            % - Declaration: values = waves.Gz(z)
            % - Parameter z: physical depths in the grid domain
            % - Returns values: depth-by-mode derivatives
            arguments (Input)
                self (1,1) IMGalerkinWaveModes
                z (:,1) double {mustBeReal,mustBeFinite}
            end
            arguments (Output)
                values (:,:) double
            end
            values = self.evaluateDerivative((self.space.P*self.coefficients)/self.space.grid.D,z,"upper");
        end
    end
end
