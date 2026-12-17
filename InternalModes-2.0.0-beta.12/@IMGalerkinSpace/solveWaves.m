function modes = solveWaves(self,evp,N2)
% Test against Q, multiply by D^2/g and solve directly for signed h.
D = self.grid.D;
m = self.grid.weights/D;
k = evp.parameters.k;
Q = self.Q;
qs = Q(end,:);
contrast = N2-evp.f0^2;
A = (D^2/evp.g)*(Q'*((m.*contrast).*Q))+D*(qs'*qs);
B = eye(self.nModes)+(k*D)^2*(Q'*(m.*Q));
A = (A+A')/2;
B = (B+B')/2;
[C,h] = eig(A,B,"chol","vector");
surfaceActive = norm(qs) > 64*eps*norm(Q,inf);
% When N^2 = f^2 the sole restoring term has rank at most one.
% Keep the null space explicitly, without assigning either internal sign.
if all(contrast == 0) && ~surfaceActive
    h(:) = 0;
elseif all(contrast == 0)
    [~,largest] = max(h);
    h((1:self.nModes) ~= largest) = 0;
end
[order,modeInfo] = waveInventory(h,surfaceActive);
h = reshape(h(order),1,[]);
C = C(:,order);
C = C./sqrt(real(sum(conj(C).*(B*C),1)));
F = self.P*C;
C = IMGalerkinSpace.orientModes(C,F,Q*C,-F(end,:));

% Evaluate the volume and surface terms separately in the original fields.
G = Q*C;
% Recover the positive frequency from its energy quotient if an almost
% vanishing frequency loses precision in the dispersion relation.
frequency = IMInternalModesNormalizationTools.frequency(evp,h);
small = real(frequency.^2) < sqrt(eps)*evp.f0^2;
if any(small)
    kinetic = sum(abs(C(:,small)).^2,1);
    vertical = (k*D)^2*abs(G(:,small)).^2;
    restoring = (m.*N2).'*vertical+(evp.g/D)*vertical(end,:);
    frequency(small) = sqrt((evp.f0^2*kinetic+restoring)./(kinetic+m.'*vertical));
end
lhs = (D^2/evp.g)*(Q'*((m.*contrast).*G))+D*qs'*G(end,:);
rhs = (C+(k*D)^2*(Q'*(m.*G))).*h;
absolute = vecnorm(lhs-rhs);
scale = (norm(A,1)+abs(h)*norm(B,1)).*vecnorm(C);
diagnostics = struct(weakResidualAbsolute=absolute,weakResidual=absolute./max(scale,realmin), ...
    orthogonalityError=norm(C'*B*C-eye(self.nModes)),surfaceActive=surfaceActive, ...
    depthSignResolved=abs(h) > (absolute+eps*scale).*vecnorm(C));
modes = IMGalerkinWaveModes(self,evp,C,h,frequency,modeInfo,diagnostics);
end

function [order,info] = waveInventory(h,surfaceActive)
% Match the v2 counted ladders. An arbitrary span can have no surface
% trace or an exact zero depth, so classification precedes reciprocation.
positive = find(h > 0);
[~,j] = sort(h(positive),"descend");
positive = positive(j);
negative = find(h < 0);
[~,j] = sort(h(negative));
negative = negative(j);
zero = find(h == 0);
order = [positive;negative;zero];
ns = double(surfaceActive && ~isempty(positive));
ni = numel(positive)-ns;
branch = [repmat("surface",ns,1);repmat("internal",ni,1); ...
    repmat("subinertial",numel(negative),1);repmat("zeroDepth",numel(zero),1)];
index = [(1:ns)';(1:ni)';(1:numel(negative))';(1:numel(zero))'];
info = table(branch+":"+string(index),branch,index,1./h(order),VariableNames=["columnLabel","branch","branchIndex","eigenvalue"]);
end
