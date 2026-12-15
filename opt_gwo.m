function out = opt_gwo(fun, lb, ub, opts)
%OPT_GWO  Grey Wolf Optimizer (Mirjalili, Mirjalili & Lewis, Adv. Eng. Softw. 2014): one of the most
%   used recent swarm optimisers (also in the MPC literature).  Included as a "popular method" baseline;
%   note that Camacho-Villalon, Dorigo & Stuetzle (ITOR 2022) show it is a PSO variant.
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  lb = lb(:)';  ub = ub(:)';  N = max(o.N, 4);
X = init_pop(lb, ub, N, o.X0);  F = fun(X);  nfe = N;
[F, ord] = sort(F);  X = X(ord,:);
Lp = X(1:3,:);  Lf = F(1:3);                                 % alpha, beta, delta
fg = Lf(1);  G = Lp(1,:);  hist = fg;  t0 = tic;
while nfe + N <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    a  = 2*(1 - nfe/o.maxNFE);
    Xn = zeros(N, D);
    for l = 1:3
        A  = 2*a*rand(N,D) - a;
        Cc = 2*rand(N,D);
        Xn = Xn + (Lp(l,:) - A.*abs(Cc.*Lp(l,:) - X));
    end
    X  = min(max(Xn/3, lb), ub);
    F  = fun(X);  nfe = nfe + N;
    Pp = [Lp; X];  Pf = [Lf(:); F(:)];                       % leaders are kept if still the best
    [Pf, ord] = sort(Pf);  Pp = Pp(ord,:);
    Lp = Pp(1:3,:);  Lf = Pf(1:3);
    if Lf(1) < fg, fg = Lf(1); G = Lp(1,:); end
    hist(end+1) = fg; %#ok<AGROW>
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
