function [mdl, info] = ts_identify_offline(y, u, o)
%TS_IDENTIFY_OFFLINE  Offline TS-MIMO identification (contribution C1).
%   Antecedents : (GK-)FCM on the premise vector z(k) = [y1(k-1) y2(k-1)].
%   Consequents : global least squares on psi = [w_1*phi, ..., w_c*phi], phi in R^9, Theta_i in R^{9x2}.
%   Model       : y(k)/ys = sum_i w_i(z) * phi(k)' * Theta_i
%   Options o   : c (4), eta (2), useGK (true), ys (0.5), us (9), noise (0.002 = noise std / ys)
if nargin < 3, o = struct(); end
c     = gf(o,'c',4);      eta = gf(o,'eta',2);   useGK = gf(o,'useGK',true);
mdl.ys = gf(o,'ys',0.5);  mdl.us = gf(o,'us',9);
noise = gf(o,'noise',0.002);

L = size(y,1);  k = 3:L;
Yh = [y(k-1,1) y(k-2,1) y(k-1,2) y(k-2,2)];
Uh = [u(k-1,1) u(k-2,1) u(k-1,2) u(k-2,2)];
Z  = y(k-1,:);          T = y(k,:)/mdl.ys;
Phi = ts_regressor(mdl, Yh, Uh);
nth = size(Phi,2);

[V, A] = fcm_gk(Z, c, eta, useGK);
W   = ts_membership(Z, V, A, eta);

Psi = zeros(numel(k), nth*c);
for i = 1:c, Psi(:, (i-1)*nth+(1:nth)) = W(:,i).*Phi; end
R     = Psi'*Psi + 1e-6*eye(nth*c);
mask  = gf(o,'mask',true(nth,2));           % nth x 2 logical: allowed regressors per output (decentralised model: no cross terms)
if all(mask(:))
    Th = R \ (Psi'*T);                      % (nth*c) x 2
else
    Th = zeros(nth*c, 2);  Pd = cell(c, 2);
    for jo = 1:2
        sl = find(repmat(mask(:,jo), c, 1));                  % regressors of output jo, all rules
        Rj = Psi(:,sl)'*Psi(:,sl) + 1e-6*eye(numel(sl));
        Th(sl,jo) = Rj \ (Psi(:,sl)'*T(:,jo));
        Rji = 10*inv(Rj);  nj = nnz(mask(:,jo));            %#ok<MINV>   own covariance per output and rule
        for i = 1:c, Pd{i,jo} = Rji((i-1)*nj + (1:nj), (i-1)*nj + (1:nj)); end
    end
end
Rinv  = inv(R);                            %#ok<MINV>
mdl.Theta = zeros(nth, 2, c);   mdl.P = zeros(nth, nth, c);
for i = 1:c
    sl = (i-1)*nth + (1:nth);
    mdl.Theta(:,:,i) = Th(sl,:);
    mdl.P(:,:,i)     = 10*Rinv(sl,sl);     % re-opened covariance for online adaptation
end
mdl.V = V;  mdl.A = A;  mdl.eta = eta;  mdl.c = c;  mdl.mask = mask;
if ~all(mask(:)), mdl.Pd = Pd; end
% online-adaptation settings (variable forgetting + dead-zone + trace bound)
mdl.wmin   = gf(o,'wmin',0.05);      % freeze rules with negligible activation
mdl.lamMin = gf(o,'lamMin',0.97);    % smallest forgetting factor
mdl.esig   = gf(o,'esig',0.02);      % normalised error at which lambda = lamMin
mdl.dz     = gf(o,'dz',2*noise);     % dead-zone on the normalised error
mdl.trmax  = 50*max(arrayfun(@(i) trace(mdl.P(:,:,i)), 1:c));

Yn = zeros(numel(k),2);
for i = 1:c, Yn = Yn + W(:,i).*(Phi*mdl.Theta(:,:,i)); end
info.rmse_train = sqrt(mean((Yn - T).^2, 1))*mdl.ys;     % [m]
end

function v = gf(s, f, d)
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
