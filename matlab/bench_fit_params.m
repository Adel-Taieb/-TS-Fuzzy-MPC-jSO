function F = bench_fit_params(D)
%BENCH_FIT_PARAMS  Linear least squares on the steady states of bench_steady (needs h1,h2,h3 measured).
%   Steady-state balances (Q_i = pump curve at V_i, thesis Eq. 3.3):
%     Q1 = cn1*sqrt(2g h1) + k13*sqrt(2g (h1-h3))
%     Q2 = cn2*sqrt(2g h2) - k32*sqrt(2g (h3-h2))
%     0  = k13*sqrt(2g (h1-h3)) - k32*sqrt(2g (h3-h2)) - cn3*sqrt(2g h3)
%   Unknowns [cn1 cn2 k13 k32 cn3], k = mu*sz.  Also gives the pump-curve gain correction factor (Q_true/Q_poly).
P = threetank_params();  g = P.g;  N = size(D.Vlist,1);
h = D.hss;  s = @(x) sign(x).*sqrt(2*g*abs(x));
Q1 = threetank_pump(D.Vlist(:,1), P);  Q2 = threetank_pump(D.Vlist(:,2), P);
M = [s(h(:,1)) zeros(N,1) s(h(:,1)-h(:,3)) zeros(N,1) zeros(N,1);
     zeros(N,1) s(h(:,2)) zeros(N,1) -s(h(:,3)-h(:,2)) zeros(N,1);
     zeros(N,2) s(h(:,1)-h(:,3)) -s(h(:,3)-h(:,2)) -s(h(:,3))];
b = [Q1; Q2; zeros(N,1)];
th = M\b;
F.cn1 = th(1); F.cn2 = th(2); F.k13 = th(3); F.k32 = th(4); F.cn3 = th(5);
F.mu13 = F.k13/P.sz;  F.mu32 = F.k32/P.sz;
F.rmse_rel = sqrt(mean(((M*th-b)./max(abs(b),1e-6)).^2));
fprintf('cn1=%.3e cn2=%.3e mu13=%.2f mu32=%.2f cn3=%.3e | rel. residual %.1f %%\n', F.cn1,F.cn2,F.mu13,F.mu32,F.cn3,100*F.rmse_rel);
fprintf('Copy these values into threetank_params.m (P.cn1, P.cn2, P.mu13, P.mu32, P.cn3).\n');
end
