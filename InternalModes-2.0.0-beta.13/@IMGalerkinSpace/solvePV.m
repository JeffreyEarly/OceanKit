function modes = solvePV(self,evp,N2)
% Diagonalize the shear energy plus the signed free-surface form.
D = self.grid.D;
m = self.grid.weights/D;
s = self.P(end,:);
ratio = evp.g/evp.parameters.g0;
alpha = (1+ratio)/D;
L = sqrt(m.*(evp.g./N2)).*self.Pz;
% Check membership of the constant independently of input order.
one = self.P'*m;
if all(self.P(:,1) == self.P(1,1))
    one(:) = 0;
    one(1) = 1/self.P(1,1);
end
hasConstant = norm(sqrt(m).*(self.P*one-1)) <= 64*eps*sqrt(self.nModes);
if alpha >= 0
    % Keep small inverse depths accurate across widely separated shears.
    [~,S,C] = svd([L;sqrt(alpha)*s],"econ");
    r = diag(S).^2;
else
    % A negative rank-one surface term permits a negative inverse depth.
    % Reproject the small roots before forming their squared shear scales.
    [C,r] = signedModes(L,s,alpha);
end
if min(abs(r)) < sqrt(eps)*max(abs(r))
    [C,r] = refineModes(C,r,L,s,alpha);
end
if alpha == 0 && hasConstant
    r(end) = 0;
end
selection = IMModeSelection.selectCounted(evp,r,self.nModes,"",zeroIndices=find(r==0).');
C = C(:,selection.sortIndex);
r = reshape(r(selection.sortIndex),1,[]);
F = self.P*C;
G = -evp.g*(self.Pz*C)./N2;
% Use the shallow interior when the surface trace vanishes. The strong
% identity G_z=rF is unavailable for a general Galerkin mode.
shallow = G(end-1,:);
G(1,:) = 0;
G(end,:) = (1+ratio)*F(end,:);
C = IMGalerkinSpace.orientModes(C,F,G,shallow);

% The constant test gives G_s = D*r*(1,F). For large |g/g0| this avoids
% amplifying cancellation in F_s. Use the identity only when it has the
% smaller error amplification, and preserve the g0=Inf and -g limits.
Fs = s*C;
Bs = ratio*Fs;
useMean = hasConstant & abs(ratio) > 1+D*abs(r);
Bs(useMean) = D*r(useMean).*(one'*C(:,useMean))-Fs(useMean);

lhs = L'*(L*C)+alpha*s'*(s*C);
absolute = vecnorm(lhs-C.*r);
scale = norm(L,1)*norm(L,inf)+abs(alpha)*norm(s)^2+abs(r);
diagnostics = struct(weakResidualAbsolute=absolute,weakResidual=absolute./max(scale,realmin), ...
    orthogonalityError=norm(C'*C-eye(self.nModes)),usedColumnBalance=useMean);
modes = IMGalerkinGeostrophicModes(self,evp,C,r,selection.modeInfo,diagnostics,Bs,N2);
end

function [C,r] = signedModes(L,s,alpha)
A = L'*L+alpha*(s'*s);
[C,r] = eig((A+A')/2,"vector");
% When the spectrum spans many decades, roundoff in the largest entries
% can overwhelm small eigenvalues. Rebuild the weak form from the original
% factors restricted to the small invariant subspace.
small = find(abs(r) < sqrt(eps)*max(abs(r)));
if ~isempty(small)
    U = C(:,small);
    Y = L*U;
    t = s*U;
    H = Y'*Y+alpha*(t'*t);
    [V,lambda] = eig((H+H')/2,"vector");
    C(:,small) = U*V;
    r(small) = lambda;
end
end

function [C,r] = refineModes(C,r,L,s,alpha)
% First-order Hermitian eigenvector correction in the rotated basis.
% Leave clustered roots together and use a unitary Cayley rotation.
Y = L*C;
t = s*C;
H = Y'*Y+alpha*(t'*t);
gap = r.'-r;
separated = abs(gap) > sqrt(eps)*(abs(r)+abs(r.'));
U = zeros(size(H),'like',H);
U(separated) = H(separated)./gap(separated);
U = (U-U')/2;
C = C+(C*U)/(eye(size(U))-U/2);
r = (sum(abs(L*C).^2,1)+alpha*abs(s*C).^2).';
end
