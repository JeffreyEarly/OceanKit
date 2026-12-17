function modes = solveGeostrophicZeroAPVModes(self,problem)
% Solve for a unit surface buoyancy response with zero interior PV.
%
% Use IMGeostrophicZeroAPVModes.atWavenumber with one positive k and
% endpoints="surface". For $$s=P(z_s)$$ the physical inversion gives
% $$[k^2 I + P_z^* M (f^2/N^2) P_z + f^2 s^*s/(gD)]c=-f^2 s^*/(gD).$$
% This response is independent of the PV basis weight g0.
%
% - Topic: Solve vertical problems
% - Declaration: bb = space.solveGeostrophicZeroAPVModes(problem)
% - Parameter problem: free-surface IMGeostrophicZeroAPVModes descriptor for the surface
% - Returns modes: IMGalerkinGeostrophicModes with unit endpoint response
arguments (Input)
    self (1,1) IMGalerkinSpace
    problem (1,1) IMGeostrophicZeroAPVModes
end
arguments (Output)
    modes (1,1) IMGalerkinGeostrophicModes
end
if problem.surfaceBoundary ~= "freeSurface" || ~isequal(problem.endpoints,"surface")
    error("IMGalerkinSpace:UnsupportedBoundary","Use a free surface and request endpoints=""surface"".");
end
if ~isscalar(problem.k)
    error("IMGalerkinSpace:InvalidWavenumber","Supply one positive wavenumber per Galerkin solve.");
end
N2 = self.stratification(problem);
m = self.grid.weights/self.grid.D;
s = self.P(end,:);
beta = problem.f0^2/(problem.g*self.grid.D);
% The normal equations impose the weak boundary condition. Factor the
% stacked operator directly to avoid squaring its condition number.
L = [problem.k*eye(self.nModes);abs(problem.f0)*sqrt(m./N2).*self.Pz;sqrt(beta)*s];
rhs = zeros(size(L,1),1);
rhs(end) = -sqrt(beta);
c = L\rhs;
absolute = norm(L'*(L*c-rhs));
scale = norm(L,1)*norm(L,inf)*norm(c)+beta*norm(s);
diagnostics = struct(weakResidualAbsolute=absolute,weakResidual=absolute/max(scale,realmin));
modes = IMGalerkinGeostrophicModes(self,problem,c,[],table(),diagnostics,1,N2);
end
