function out = opt_pso(fun, lb, ub, opts)
%OPT_PSO  Standard PSO with linearly decreasing inertia (baseline).
%   fun : @(X) -> Ps x 1 (vectorised);  lb, ub : 1 x D.   out : x, f, nfe, hist
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  N = o.N;
X = init_pop(lb, ub, N, o.X0);  V = zeros(N,D);  vmax = 0.2*(ub - lb);
F = fun(X);  nfe = N;
Pb = X;  Fb = F;  [fg, ig] = min(F);  G = X(ig,:);  hist = fg;  t0 = tic;
while nfe + N <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    w = o.w_max - (o.w_max - o.w_min)*nfe/o.maxNFE;
    V = w*V + o.c1*rand(N,D).*(Pb - X) + o.c2*rand(N,D).*(G - X);
    V = max(min(V, vmax), -vmax);
    X = min(max(X + V, lb), ub);
    F = fun(X);  nfe = nfe + N;
    imp = F < Fb;  Pb(imp,:) = X(imp,:);  Fb(imp) = F(imp);
    [fb, ib] = min(Fb);
    if fb < fg, fg = fb; G = Pb(ib,:); end
    hist(end+1) = fg; %#ok<AGROW>
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
