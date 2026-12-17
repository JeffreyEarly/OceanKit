function N2 = stratification(self,problem)
% Use only the supplied grid. Leave neutral intervals to the paired solver.
if ~isequal(self.grid.zDomain,problem.zDomain)
    error("IMGalerkinSpace:DomainMismatch","The problem and trial grid must have the same physical endpoints.");
end
if problem.f0 == 0
    error("IMGalerkinSpace:ZeroCoriolis","Use a nonzero Coriolis parameter for the reduced solve.");
end
N2 = problem.N2(self.grid.z);
if ~isequal(size(N2),size(self.grid.z)) || ~isreal(N2) || any(~isfinite(N2) | N2 <= 0)
    error("IMGalerkinSpace:InvalidStratification", ...
        "Return a finite, positive N2 at every grid point. Use the paired geostrophic solver for neutral layers.");
end
end
