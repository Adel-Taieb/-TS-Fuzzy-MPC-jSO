function mdl = ts_rls_update(mdl, Yh, Uh, z, ynew)
%TS_RLS_UPDATE  One recursive step on the consequent parameters (contribution C1).
%   Variable-forgetting weighted RLS with (i) dead-zone, (ii) freezing of non-excited rules,
%   (iii) covariance trace bound (anti-windup).  Antecedents stay fixed.
%   Yh (1x4), Uh (1x4) : regressor data,  z (1x2) : premise,  ynew (1x2) : measured output.
Phi = ts_regressor(mdl, Yh, Uh);                 % 1 x 9
w   = ts_membership(z, mdl.V, mdl.A, mdl.eta);   % 1 x c
yhat = zeros(1,2);
for i = 1:mdl.c, yhat = yhat + w(i)*(Phi*mdl.Theta(:,:,i)); end
e  = ynew/mdl.ys - yhat;                         % 1 x 2 (normalised)
if isfield(mdl,'Pd')                             % decentralised model: one independent RLS per output (own regressors, own covariance)
    mdl = rls_decentralised(mdl, Phi, w, e);  return;
end
en = norm(e);
if en < mdl.dz, return; end                      % dead-zone: no update
lam = max(mdl.lamMin, 1 - (1 - mdl.lamMin)*min(1, (en/mdl.esig)^2));
for i = 1:mdl.c
    if w(i) < mdl.wmin, continue; end
    psi = w(i)*Phi';                              % 9 x 1
    Pi  = mdl.P(:,:,i);
    K   = Pi*psi / (lam + psi'*Pi*psi);
    mdl.Theta(:,:,i) = mdl.Theta(:,:,i) + K*e;
    Pi  = (Pi - K*(psi'*Pi)) / lam;
    Pi  = 0.5*(Pi + Pi');
    tr  = trace(Pi);
    if tr > mdl.trmax, Pi = Pi*mdl.trmax/tr; end
    mdl.P(:,:,i) = Pi;
end
end

function mdl = rls_decentralised(mdl, Phi, w, e)
for jo = 1:2
    ej = e(jo);
    if abs(ej) < mdl.dz, continue; end
    lam = max(mdl.lamMin, 1 - (1 - mdl.lamMin)*min(1, (abs(ej)/mdl.esig)^2));
    sel = find(mdl.mask(:,jo));
    for i = 1:mdl.c
        if w(i) < mdl.wmin, continue; end
        psi = w(i)*Phi(sel)';
        Pi  = mdl.Pd{i,jo};
        K   = Pi*psi / (lam + psi'*Pi*psi);
        mdl.Theta(sel,jo,i) = mdl.Theta(sel,jo,i) + K*ej;
        Pi  = (Pi - K*(psi'*Pi)) / lam;  Pi = 0.5*(Pi + Pi');
        tr  = trace(Pi);  tm = mdl.trmax*numel(sel)/size(Phi,2);
        if tr > tm, Pi = Pi*tm/tr; end
        mdl.Pd{i,jo} = Pi;
    end
end
end
