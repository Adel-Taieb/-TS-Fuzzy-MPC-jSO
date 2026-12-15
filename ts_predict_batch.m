function [Yp, Uf] = ts_predict_batch(mdl, y0, y_1, u_1, Upath, Nu, Np, fb)
%TS_PREDICT_BATCH  Vectorised multi-step prediction of the TS-MIMO model for a whole population.
%   y0  (1x2) = y(k),  y_1 (1x2) = y(k-1),  u_1 (1x2) = u(k-1)
%   Upath : Ps x 2 x Nu   absolute inputs u(k), ..., u(k+Nu-1)  (already repaired/clipped)
%   For j > Nu the input is held (fb = []) or given by the dual-mode terminal law (fb struct):
%       u_n = fb.ur + (x_n - fb.xr) * fb.L',   x_n = [y(k+j-1) y(k+j-2) u(k+j-2)] / scaling
%   Yp : Ps x 2 x Np predicted outputs y(k+1..k+Np);   Uf : Ps x 2 x Np applied inputs.
Ps = size(Upath,1);  ys = mdl.ys;  us = mdl.us;  c = mdl.c;
ya = repmat(y0 ,Ps,1);  yb = repmat(y_1,Ps,1);  up = repmat(u_1,Ps,1);
Yp = zeros(Ps,2,Np);    Uf = zeros(Ps,2,Np);
for j = 1:Np
    if j <= Nu
        uj = Upath(:,:,j);
    elseif isempty(fb)
        uj = up;
    else
        xn = [ya/ys, yb/ys, up/us];
        un = fb.ur + (xn - fb.xr)*fb.L';
        uj = min(max(un*us, fb.umin), fb.umax);
    end
    Phi = ts_regressor(mdl, [ya(:,1) yb(:,1) ya(:,2) yb(:,2)], [uj(:,1) up(:,1) uj(:,2) up(:,2)]);
    W   = ts_membership(ya, mdl.V, mdl.A, mdl.eta);
    yn  = zeros(Ps,2);
    for i = 1:c, yn = yn + W(:,i).*(Phi*mdl.Theta(:,:,i)); end
    ynew = min(max(yn*ys, 0), 2);                 % numerical safeguard
    Yp(:,:,j) = ynew;  Uf(:,:,j) = uj;
    yb = ya;  ya = ynew;  up = uj;
end
end
