function M = closed_loop_metrics(R, sc, Ts)
%CLOSED_LOOP_METRICS  IAE/ISE/ITAE per output, RMSI per pump, overshoot, settling time, Tc statistics.
Y = R.Y;  r = R.ref;  E = Y - r;  Tn = size(Y,1);  t = (1:Tn)'*Ts;
M.IAE  = sum(abs(E),1)*Ts;   M.ISE = sum(E.^2,1)*Ts;   M.ITAE = sum(t.*abs(E),1)*Ts;
dU = diff([R.U(1,:); R.U], 1, 1);
M.RMSI = sqrt(mean(dU.^2, 1));
M.Tc_mean = mean(R.Tc);  M.Tc_max = max(R.Tc);  M.Tc_p95 = prctile_simple(R.Tc, 95);
M.NFE_mean = mean(R.NFE);
st = sc.steps;  os = nan(size(st,1),1);  ts = nan(size(st,1),1);
for q = 1:size(st,1)
    k0 = st(q,1);  ch = st(q,2);  rold = st(q,3);  rnew = st(q,4);
    nxt = st(st(:,1) > k0, 1);  k1 = min([nxt; Tn+1]) - 1;   % window until next step
    seg = Y(k0:k1, ch);  amp = rnew - rold;
    os(q) = max(0, max(sign(amp)*(seg - rnew)))/abs(amp)*100;
    out = find(abs(seg - rnew) > 0.02*abs(amp), 1, 'last');   % 2% band
    if isempty(out), ts(q) = 0; elseif out < numel(seg), ts(q) = out*Ts; else, ts(q) = nan; end
end
M.OS_mean = mean(os, 'omitnan');  M.Ts_mean = mean(ts, 'omitnan');  M.OS = os;  M.Tset = ts;
M.hmax_viol = sum(Y(:) > 0.55);
end

function p = prctile_simple(x, q)
x = sort(x(:));  n = numel(x);  i = max(1, min(n, ceil(q/100*n)));  p = x(i);
end
