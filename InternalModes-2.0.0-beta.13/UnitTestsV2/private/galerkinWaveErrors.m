function [hError,shapeError] = galerkinWaveErrors(waves,ref)
% Match each reference independently by normalized wave-energy overlap.
evaluate = @(modes) [sqrt(ref.m).*modes.F(ref.z); ref.kD*sqrt(ref.m).*modes.G(ref.z)];
target = evaluate(ref.waves);
candidate = evaluate(waves);
overlap = (target./vecnorm(target))'*(candidate./vecnorm(candidate));
overlap(ref.waves.modeInfo.branch ~= waves.modeInfo.branch.') = 0;
[best,index] = max(abs(overlap),[],2);
assert(all(best > 0.9) && numel(unique(index)) == numel(index),"Leading wave matches must be unambiguous.");
phase = sign(diag(overlap(:,index)))';
hError = max(abs(waves.h(index)./ref.waves.h-1));
shapeError = max(vecnorm(candidate(:,index).*phase-target)./vecnorm(target));
end
