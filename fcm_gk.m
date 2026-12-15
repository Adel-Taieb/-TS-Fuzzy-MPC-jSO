function [V, A, U] = fcm_gk(Z, c, eta, useGK, maxIt)
%FCM_GK  Fuzzy c-means (useGK=false) or Gustafson-Kessel (useGK=true) clustering.
%   Z : L x n data (premise variables),  c : number of clusters,  eta : fuzziness (>1)
%   V : c x n centres,  A : n x n x c norm-inducing matrices,  U : c x L memberships.
%   d^2_il = (z_l - v_i)' A_i (z_l - v_i);  for FCM, A_i = I.
if nargin < 3 || isempty(eta),   eta = 2;      end
if nargin < 4 || isempty(useGK), useGK = true; end
if nargin < 5 || isempty(maxIt), maxIt = 200;  end
[L, n] = size(Z);
idx = randperm(L, c);  V = Z(idx,:);
A = repmat(eye(n), [1 1 c]);
U = zeros(c, L);  rho = ones(1,c);
for it = 1:maxIt
    D2 = zeros(c, L);
    for i = 1:c
        dz = Z - V(i,:);
        D2(i,:) = sum((dz*A(:,:,i)).*dz, 2)';
    end
    D2 = max(D2, 1e-12);
    E  = D2.^(-1/(eta-1));
    Un = E ./ sum(E, 1);
    Um = Un.^eta;
    V  = (Um*Z) ./ sum(Um, 2);
    if useGK
        for i = 1:c
            dz = Z - V(i,:);
            Fi = (dz' * (dz .* Um(i,:)')) / sum(Um(i,:));
            Fi = Fi + 1e-8*trace(Fi)/n*eye(n);         % regularisation
            A(:,:,i) = (rho(i)*det(Fi))^(1/n) * inv(Fi); %#ok<MINV>
        end
    end
    if max(abs(Un(:) - U(:))) < 1e-5, U = Un; break; end
    U = Un;
end
end
