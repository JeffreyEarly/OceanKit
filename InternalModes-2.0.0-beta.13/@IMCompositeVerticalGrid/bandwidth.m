function grid = bandwidth(background,options)
% Construct one Lobatto rule per element using the whole-column bandwidth.
%
% A metric breakpoint helps represent the stratification. An interface
% starts a new polynomial and quadrature rule. The Neumann filter acts
% across interfaces and leaves the physical stratification unchanged.
% The default length is $$2.5D/(N_{\mathrm{unique}}-1)$$.
%
% ```matlab
% grid = IMCompositeVerticalGrid.bandwidth(background,interfaces=-50,nPoints=[1536 512],smoothingLength=0);
% ```
%
% - Topic: Create a composite grid
% - Declaration: grid = IMCompositeVerticalGrid.bandwidth(background,options)
% - Parameter background: IMBackground for the full column
% - Parameter options.interfaces: strictly increasing interior depths in meters, empty for one element
% - Parameter options.nPoints: Lobatto point counts from bottom to surface, at least three per element
% - Parameter options.smoothingLength: filter length in meters, zero for raw bandwidth
% - Parameter options.breakpoints: interior depths where the stratification is nonsmooth
% - Returns grid: composite grid with the common metric diagnostics in design
arguments (Input)
    background (1,1) IMBackground
    options.interfaces (1,:) double {mustBeReal,mustBeFinite} = zeros(1,0)
    options.nPoints (1,:) double {mustBeReal} = []
    options.smoothingLength double {mustBeReal} = []
    options.breakpoints (1,:) double {mustBeReal,mustBeFinite} = zeros(1,0)
end
arguments (Output)
    grid (1,1) IMCompositeVerticalGrid
end
edges = [background.zDomain(1) options.interfaces background.zDomain(2)];
if any(diff(edges) <= 0)
    error("IMCompositeVerticalGrid:InvalidInterfaces","Supply strictly increasing interfaces inside the background domain.");
end
counts = options.nPoints;
if numel(counts) ~= numel(edges)-1 || any(~isfinite(counts) | counts < 3 | counts ~= fix(counts))
    error("IMCompositeVerticalGrid:InvalidPointCounts","Supply one integer nPoints value of at least three per element, ordered from bottom to surface.");
end
metricOptions = rmfield(options,["interfaces","nPoints"]);
if isscalar(counts)
    args = namedargs2cell(metricOptions);
    element = IMVerticalGrid.bandwidth(background,counts,args{:});
    grid = IMCompositeVerticalGrid(element);
    grid.design = element.design;
    return
end

nUnique = 1+sum(counts-1);
[q,design] = IMVerticalGrid.bandwidthMetric(background,nUnique,metricOptions);
elements = cell(size(counts));
for e = 1:numel(counts)
    domain = edges(e:e+1);
    metric = restrict(q,domain);
    % Chebfun retains the original point value at a breakpoint. At a jump
    % each endpoint Jacobian must use the limit from inside its element.
    if e > 1
        metric.pointValues(1) = feval(q,domain(1),'right');
    end
    if e < numel(counts)
        metric.pointValues(end) = feval(q,domain(2),'left');
    end
    elements{e} = IMVerticalGrid.fromMetric(metric,counts(e));
end
grid = IMCompositeVerticalGrid([elements{:}]);
grid.design = design;
end
