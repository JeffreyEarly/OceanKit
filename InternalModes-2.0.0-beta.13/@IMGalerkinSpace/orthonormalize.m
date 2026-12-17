function [P,T,info] = orthonormalize(profiles,m,rankTolerance)
% Ordered, depth-weighted QR with a rank test in dimensionless coordinates.
n = size(profiles,2);
if n > numel(m)
    error("IMGalerkinSpace:RankDeficient","%d grid points cannot resolve %d independent profiles. Increase the grid resolution or supply fewer columns.",numel(m),n);
end

% Bound the real and imaginary parts before computing RMS amplitudes.
% Squaring the original samples can overflow or underflow solely from units.
amplitude = max(max(abs(real(profiles)),abs(imag(profiles))),[],1);
if any(amplitude == 0)
    error("IMGalerkinSpace:RankDeficient","Profile %d is identically zero. Remove it from the supplied span.",find(amplitude == 0,1));
end
rootWeight = sqrt(m);
weighted = rootWeight.*(profiles./amplitude);
lengths = vecnorm(weighted,2,1);
columnRMS = amplitude.*lengths;
if any(~isfinite(columnRMS) | columnRMS == 0)
    error("IMGalerkinSpace:InvalidScale","A profile RMS lies outside the floating-point range. Rescale the input profiles.");
end

% An unpivoted factorization preserves the trial order. The spectrum of
% the small R detects dependence without squaring the condition number.
[U,R] = qr(weighted./lengths,"econ");
sigma = svd(R);
numericalRank = nnz(sigma > rankTolerance*sigma(1));
if numericalRank < n
    error("IMGalerkinSpace:RankDeficient", ...
        "The scaled profiles have rank %d of %d at relative tolerance %.3g (smallest relative singular value %.3g). Remove dependent columns or refine the grid.", ...
        numericalRank,n,rankTolerance,sigma(end)/sigma(1));
end

% Match the input phases by making the diagonal of R positive. Form P
% from the orthogonal factor, avoiding a solve with a poorly conditioned R.
phase = sign(diag(R));
P = (U.*phase.')./rootWeight;
T = (conj(phase).*R).*columnRMS;
if all(profiles(:,1) == profiles(1,1))
    % Roundoff in an exactly constant column can be amplified by D_z.
    P(:,1) = sign(profiles(1,1))/sqrt(sum(m));
end
info = struct(rank=numericalRank,rankTolerance=rankTolerance,columnRMS=columnRMS, ...
    singularValues=sigma,conditionNumber=sigma(1)/sigma(end), ...
    orthogonalityError=norm(P'*(m.*P)-eye(n),2));
end
