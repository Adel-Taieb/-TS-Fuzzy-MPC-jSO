function W = ts_membership(Z, V, A, eta)
%TS_MEMBERSHIP  Normalised rule weights w_i(z) from (GK-)FCM prototypes.
%   Z : N x n premise vectors,  V : c x n,  A : n x n x c  ->  W : N x c (rows sum to 1).
c  = size(V,1);  N = size(Z,1);
D2 = zeros(N, c);
for i = 1:c
    dz = Z - V(i,:);
    D2(:,i) = sum((dz*A(:,:,i)).*dz, 2);
end
D2 = max(D2, 1e-12);
E  = D2.^(-1/(eta-1));
W  = E ./ sum(E, 2);
end
