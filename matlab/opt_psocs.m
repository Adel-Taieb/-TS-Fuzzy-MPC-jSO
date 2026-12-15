function out = opt_psocs(fun, lb, ub, opts)
%OPT_PSOCS  PSOCS of Taieb et al. (ISA Trans. 2022), Eqs. (36)-(38): PSO social terms + Levy walk
%   x <- x + delta*stepsize*randn + (1-delta)*( r1*(Pbest-x) + r2*(Gbest-x) ),
%   stepsize = 0.01*step.*(x - Gbest),  then abandonment of the worst pa fraction (Eq. 38).
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  N = o.N;
X = init_pop(lb, ub, N, o.X0);  F = fun(X);  nfe = N;
Pb = X;  Fb = F;  [fg, ig] = min(Fb);  G = Pb(ig,:);  hist = fg;  t0 = tic;
while nfe + 2*N <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    step = levy_step(N,D,o.beta);
    ssz  = 0.01*step.*(X - G);
    X    = X + o.delta*ssz.*randn(N,D) + (1-o.delta)*(rand(N,D).*(Pb - X) + rand(N,D).*(G - X));
    X    = min(max(X, lb), ub);
    F    = fun(X);  nfe = nfe + N;
    imp  = F < Fb;  Pb(imp,:) = X(imp,:);  Fb(imp) = F(imp);
    % abandon the worst pa fraction of nests
    [~, ord] = sort(F, 'descend');  k = max(1, round(o.pa*N));  w = ord(1:k);
    X(w,:) = min(max(X(w,:) + rand(k,1).*(X(randi(N,k,1),:) - X(randi(N,k,1),:)), lb), ub);
    F(w)   = fun(X(w,:));  nfe = nfe + k;
    imp = F < Fb;  Pb(imp,:) = X(imp,:);  Fb(imp) = F(imp);
    [fb, ib] = min(Fb);
    if fb < fg, fg = fb; G = Pb(ib,:); end
    hist(end+1) = fg; %#ok<AGROW>
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
