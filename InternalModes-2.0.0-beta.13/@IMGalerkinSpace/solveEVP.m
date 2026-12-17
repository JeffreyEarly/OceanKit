function modes = solveEVP(self,evp)
% Solve the fixed-wavenumber wave or geostrophic APV problem in this space.
%
% Both families retain every direction. The wave test functions are the
% bottom primitives Q, with F = P*C and G = Q*C. The PV tests are P,
% with F = P*C and independent physical boundary traces for G.
% A small weak residual alone cannot certify pointwise accuracy.
%
% - Topic: Solve vertical problems
% - Declaration: modes = space.solveEVP(evp)
% - Parameter evp: free-surface waveModesAtWavenumber or geostrophicAPVModes descriptor
% - Returns modes: IMGalerkinWaveModes or IMGalerkinGeostrophicModes on the supplied grid
arguments (Input)
    self (1,1) IMGalerkinSpace
    evp (1,1) IMInternalModes
end
arguments (Output)
    modes (1,1) IMGalerkinModes
end
switch evp.name
    case "waveModesAtWavenumber"
        top = evp.surfaceBoundary;
        bottom = evp.bottomBoundary;
        if top.a ~= 0 || top.b == 0 || top.b ~= top.c || top.d ~= 0 || bottom.b ~= 0 || bottom.c ~= 0 || bottom.d ~= 0
            error("IMGalerkinSpace:UnsupportedBoundary","Use a free surface and a Dirichlet bottom for waves.");
        end
        if evp.parameters.k <= 0
            error("IMGalerkinSpace:InvalidWavenumber","Supply a positive horizontal wavenumber.");
        end
        modes = self.solveWaves(evp,self.stratification(evp));
    case "geostrophicAPVModes"
        if evp.parameters.surfaceBoundary ~= "freeSurface" || evp.parameters.gd ~= Inf || evp.parameters.g0 == 0
            error("IMGalerkinSpace:UnsupportedBoundary","Use a free surface, gd=Inf and signed nonzero g0 or g0=Inf.");
        end
        modes = self.solvePV(evp,self.stratification(evp));
    otherwise
        error("IMGalerkinSpace:UnsupportedFamily","Use waveModesAtWavenumber or geostrophicAPVModes.");
end
end
