function C = orientModes(C,F,G,inwardSlope)
% Extend shallowInteriorGPositive to complex trial coordinates. A weak
% solution can have both surface traces zero even when G is nontrivial.
tol = IMModeOrientationTools.relativeTolerance;
scaleG = max(abs(G),[],1);
[scaleF,iF] = max(abs(F),[],1);
reference = G(end,:);
useSlope = abs(reference) <= tol*scaleG;
reference(useSlope) = inwardSlope(useSlope);
usePeak = abs(reference) <= tol*scaleG;
[~,iG] = max(abs(G),[],1);
columns = 1:size(C,2);
peakG = G(sub2ind(size(G),iG,columns));
reference(usePeak) = peakG(usePeak);
useF = scaleG <= tol*scaleF & abs(inwardSlope) <= tol*scaleF;
peakF = F(sub2ind(size(F),iF,columns));
reference(useF) = peakF(useF);
C = C.*conj(sign(reference));
end
