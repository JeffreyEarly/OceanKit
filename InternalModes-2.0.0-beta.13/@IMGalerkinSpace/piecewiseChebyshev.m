function space = piecewiseChebyshev(source,options)
% Build a continuous polynomial space from stratification or a mapped grid.
%
% With a background, split at interior sign changes of $$N^2-f_0^2$$.
% An isolated tangency or endpoint root creates no interface. Specify
% interfaces explicitly for an interval of equality. Use `interfaces=[]`
% to force one element. Smoothing affects the map alone.
%
% The starting degrees and quadrature counts are 136 and 1536 for one
% element, or [136 20] and [1536 512] for a weakly stratified surface
% layer or one explicitly supplied interface. For multiple interfaces or
% a detected weak bottom layer, supply the degrees explicitly. In those
% cases the initial counts are $$2p_e+1$$ unless specified.
% Each degree $$p_e$$ adds $$p_e$$ directions to the global constant.
% Refine the degrees and quadrature independently to check accuracy.
%
% With an existing grid, supply the degree of each element. The factory
% retains the grid's original nodes, weights, metric and calculus.
%
% ```matlab
% space = IMGalerkinSpace.piecewiseChebyshev(background);
% refined = IMGalerkinSpace.piecewiseChebyshev(space.grid,degree=space.diagnostics.degree+2);
% ```
%
% - Topic: Create a Galerkin space
% - Declaration: space = IMGalerkinSpace.piecewiseChebyshev(source,options)
% - Parameter source: IMBackground, IMVerticalGrid or IMCompositeVerticalGrid
% - Parameter options.interfaces: interior depths in meters, ordered bottom to surface, overriding detection
% - Parameter options.degree: positive integer polynomial degree per element, ordered bottom to surface
% - Parameter options.quadraturePoints: Lobatto count per element, at least three and greater than the degree
% - Parameter options.smoothingLength: bandwidth filter length in meters, default zero
% - Parameter options.breakpoints: interior depths where the stratification is nonsmooth
% - Parameter options.rankTolerance: relative rank cutoff passed to IMGalerkinSpace
% - Returns space: depth-orthonormal basis, one-sided derivatives, continuous primitives and diagnostics
arguments (Input)
    source (1,1) {mustBeA(source,["IMBackground","IMVerticalGrid","IMCompositeVerticalGrid"])}
    options.interfaces (1,:) double {mustBeReal,mustBeFinite}
    options.degree (1,:) double {mustBeReal}
    options.quadraturePoints (1,:) double {mustBeReal}
    options.smoothingLength (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.breakpoints (1,:) double {mustBeReal,mustBeFinite}
    options.rankTolerance (1,1) double
end
arguments (Output)
    space (1,1) IMGalerkinSpace
end

fromBackground = isa(source,"IMBackground");
if fromBackground
    if ~isfield(options,"breakpoints"), options.breakpoints = zeros(1,0); end
    if ~isfield(options,"smoothingLength"), options.smoothingLength = 0; end
    if isfield(options,"interfaces")
        interfaces = options.interfaces;
        useSurfaceDefaults = isscalar(interfaces);
    else
        [interfaces,useSurfaceDefaults] = IMGalerkinSpace.detectInterfaces(source,options.breakpoints);
    end
else
    if any(isfield(options,["interfaces","quadraturePoints","smoothingLength","breakpoints"]))
        error("IMGalerkinSpace:GridOptions","A supplied grid fixes the interfaces, quadrature and map. Pass only degree and optional rankTolerance.");
    end
    grid = source;
    if isempty(grid.calculus)
        error("IMGalerkinSpace:MissingCalculus","Supply a mapped Lobatto grid with calculus.");
    end
    if isa(grid,"IMCompositeVerticalGrid")
        interfaces = grid.interfaces;
        counts = [grid.elements.nPoints];
    else
        interfaces = zeros(1,0);
        counts = grid.nPoints;
    end
end

nElements = 1+numel(interfaces);
if isfield(options,"degree")
    degree = options.degree;
elseif ~fromBackground || (nElements > 1 && ~useSurfaceDefaults)
    error("IMGalerkinSpace:DegreeRequired","Interfaces at %s m. Specify degree with %d entries in bottom-to-surface order.",mat2str(interfaces,12),nElements);
elseif nElements == 1
    degree = 136;
else
    degree = [136 20];
end
if numel(degree) ~= nElements || any(~isfinite(degree) | degree < 1 | degree ~= fix(degree))
    error("IMGalerkinSpace:InvalidDegree","Supply one positive integer degree per element in bottom-to-surface order.");
end
if fromBackground
    if isfield(options,"quadraturePoints")
        counts = options.quadraturePoints;
    elseif nElements == 1
        counts = 1536;
    elseif useSurfaceDefaults
        counts = [1536 512];
    else
        % Resolve degree-2p products in the native coordinate. The mapped
        % physical weights may require additional quadrature refinement.
        counts = 2*degree+1;
    end
    if numel(counts) ~= nElements || any(~isfinite(counts) | counts < 3 | counts ~= fix(counts))
        error("IMGalerkinSpace:InvalidQuadraturePoints","Supply one integer quadrature count of at least three per element.");
    end
end
if any(counts <= degree)
    error("IMGalerkinSpace:InsufficientQuadrature","Each element requires more Lobatto points than its polynomial degree.");
end
if fromBackground
    grid = IMCompositeVerticalGrid.bandwidth(source,interfaces=interfaces,nPoints=counts,smoothingLength=options.smoothingLength,breakpoints=options.breakpoints);
end

profiles = IMGalerkinSpace.chebyshevProfiles(grid,degree);
factoryFields = setdiff(fieldnames(options),{'rankTolerance'});
constructorArgs = namedargs2cell(rmfield(options,factoryFields));
space = IMGalerkinSpace(grid,profiles,constructorArgs{:});
space.diagnostics.interfaces = interfaces;
space.diagnostics.degree = degree;
space.diagnostics.quadraturePoints = counts;
space.diagnostics.gridDesign = grid.design;
space.diagnostics.smoothingLength = [];
if isfield(grid.design,"smoothingLength")
    space.diagnostics.smoothingLength = grid.design.smoothingLength;
end
end
