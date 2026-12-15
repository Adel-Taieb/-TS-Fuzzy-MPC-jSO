function Phi = ts_regressor(mdl, Yh, Uh)
%TS_REGRESSOR  Normalised regressor  [y1(k-1) y1(k-2) y2(k-1) y2(k-2) u1(k-1) u1(k-2) u2(k-1) u2(k-2) 1].
%   Yh : N x 4 raw levels,  Uh : N x 4 raw voltages.
Phi = [Yh/mdl.ys, Uh/mdl.us, ones(size(Yh,1),1)];
end
