function N2 = stratification(self,problem)
% Sample the physical stratification independently of the grid metric.
if ~isequal(self.grid.zDomain,problem.zDomain)
    error("IMGalerkinSpace:DomainMismatch","The problem and trial grid must have the same physical endpoints.");
end
if problem.f0 == 0
    error("IMGalerkinSpace:ZeroCoriolis","Use a nonzero Coriolis parameter for the reduced solve.");
end
grid = self.grid;
N2 = problem.N2(grid.z);
if ~isequal(size(N2),size(grid.z)) || ~isreal(N2) || any(~isfinite(N2))
    error("IMGalerkinSpace:InvalidStratification","Return one finite real N2 value per grid point.");
end
if isa(grid,"IMCompositeVerticalGrid") && ~isempty(grid.interfaces)
    % A point value at a jump cannot represent both endpoint limits.
    % Use the adjacent physical pieces, even on a smoothed bandwidth grid.
    joins = grid.interfaces;
    profile = chebfun(problem.N2,[grid.zDomain(1) joins grid.zDomain(2)],'splitting','on');
    lower = find(diff(grid.valueIndex) == 0);
    rows = [lower lower+1];
    limits = [feval(profile,joins(:),'left') feval(profile,joins(:),'right')];
    % Preserve exact point samples at smooth joins, including N^2 = f^2.
    pointValues = reshape(N2(rows),size(rows));
    keep = abs(limits-pointValues) <= 64*eps(max(abs(N2)));
    limits(keep) = pointValues(keep);
    N2(rows(:)) = limits(:);
end
if any(~isfinite(N2) | N2 <= 0)
    error("IMGalerkinSpace:InvalidStratification", ...
        "Return a finite, positive N2 at every grid point. Use the paired geostrophic solver for neutral layers.");
end
end
