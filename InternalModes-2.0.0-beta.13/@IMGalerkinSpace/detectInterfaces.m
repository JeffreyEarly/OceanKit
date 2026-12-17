function [interfaces,weakSurface] = detectInterfaces(background,breakpoints)
% Locate sign changes of the physical contrast before stretching the grid.
domain = background.zDomain;
interior = unique(breakpoints(breakpoints > domain(1) & breakpoints < domain(2)));
fSquared = background.f0^2;
contrast = @(z) background.N2(z)-fSquared;
profile = chebfun(contrast,[domain(1) interior domain(2)],'splitting','on');
if any(get(profile,'vscale-local') == 0)
    error("IMGalerkinSpace:AmbiguousInterfaces","N2 equals f0^2 over an interval. Specify interfaces explicitly, or use interfaces=[] for one element.");
end

% Include every join so a sign-changing jump uses its exact depth. Snap
% nearby roots to joins and endpoints before comparing the open intervals.
z = roots(profile,'nojump','nozerofun');
tolerance = 128*eps(max(abs(domain)));
z(ismembertol(z,profile.domain,tolerance,DataScale=1)) = [];
edges = unique([profile.domain z(:).']);

% Two interior samples avoid mistaking a midpoint tangency for a layer.
% A multiple root can split into a pair enclosing only subtraction noise.
probes = edges(1:end-1)+[1/3;2/3].*diff(edges);
values = contrast(probes);
resolved = find(max(abs(values),[],1) > 64*eps(fSquared));
signs = sign(sum(values(:,resolved),1));
changes = signs(1:end-1).*signs(2:end) < 0;
interfaces = edges(resolved(changes)+1);
weakSurface = isscalar(interfaces) && signs(1) > 0;
end
