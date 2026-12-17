function values = evaluateSeries(series,x,derivativeOrder)
% For x=(z_s-z)/D, sum cos(m*pi*x)/(m^2+n^2) over all positive m
% analytically before differentiating. A finite cosine sum would force
% zero shear at the surface. Each exponential below has a nonpositive
% argument, even for the largest retained diffusion index.
values = zeros(numel(x),numel(series.eigenvalues));
if isempty(values), return; end
n = series.index;
rate = pi*n;
denominator = 1-exp(-2*rate);
% Bound the temporary kernel size for long depth vectors.
for start = 1:1024:numel(x)
    rows = start:min(start+1023,numel(x));
    direct = exp(-x(rows)*rate);
    reflected = exp(-(2-x(rows))*rate);
    if derivativeOrder == 0
        kernel = (direct+reflected).*(pi./(2*n.*denominator))-0.5./n.^2;
    else
        % Derivative with respect to increasing z/D, hence minus d/dx.
        kernel = (direct-reflected).*((pi^2/2)./denominator);
    end
    values(rows,:) = kernel*series.coefficients;
end
end
