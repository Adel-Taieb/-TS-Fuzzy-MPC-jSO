function out = opt_cs(fun, lb, ub, opts)
%OPT_CS  Cuckoo Search (Yang & Deb) with Levy flights and nest abandonment (baseline).
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  N = o.N;
X = init_pop(lb, ub, N, o.X0);  F = fun(X);  nfe = N;
[fg, ig] = min(F);  G = X(ig,:);  hist = fg;  t0 = tic;
while nfe + 2*N <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    % Levy flight around the best nest
    st = o.alpha*0.01*levy_step(N,D,o.beta).*(X - G).*randn(N,D);
    Xn = min(max(X + st, lb), ub);  Fn = fun(Xn);  nfe = nfe + N;
    b = Fn < F;  X(b,:) = Xn(b,:);  F(b) = Fn(b);
    % discovery / abandonment of a fraction pa of nests
    K  = rand(N,D) < o.pa;
    Xd = min(max(X + rand(N,1).*(X(randperm(N),:) - X(randperm(N),:)).*K, lb), ub);
    Fd = fun(Xd);  nfe = nfe + N;
    b = Fd < F;  X(b,:) = Xd(b,:);  F(b) = Fd(b);
    [fb, ib] = min(F);
    if fb < fg, fg = fb; G = X(ib,:); end
    hist(end+1) = fg; %#ok<AGROW>
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
