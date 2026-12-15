function out = opt_lshade(fun, lb, ub, opts)
%OPT_LSHADE  L-SHADE (Tanabe & Fukunaga, CEC 2014): current-to-pbest/1/bin, external archive,
%   success-history adaptation of F and CR (weighted Lehmer means, terminal CR value) and linear
%   population-size reduction.  p = 0.11, H = 6, archive rate 2.6, Nmin = 4.
%   Re-implementation from the published description (not the authors' code): for the final paper,
%   cross-check against the official code on the CEC suite.
%   Initial population: opts.N (the original paper uses 18*D, set by optimizer_registry).
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  lb = lb(:)';  ub = ub(:)';
N0 = o.N;  Nmin = min(4, N0);  H = 6;  pbr = 0.11;  arate = 2.6;
X = init_pop(lb, ub, N0, o.X0);  F = fun(X);  nfe = N0;  N = N0;
MF = 0.5*ones(H,1);  MCR = 0.5*ones(H,1);  k = 1;
Arch = zeros(0,D);
[fg, ig] = min(F);  G = X(ig,:);  hist = fg;  t0 = tic;
while nfe + N <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    [F, ord] = sort(F);  X = X(ord,:);                    % best first
    r  = randi(H, N, 1);
    CR = MCR(r) + 0.1*randn(N,1);
    CR(MCR(r) < 0) = 0;                                   % terminal value
    CR = min(max(CR, 0), 1);
    Fm = MF(r) + 0.1*tan(pi*(rand(N,1) - 0.5));
    bad = Fm <= 0;
    while any(bad)
        Fm(bad) = MF(r(bad)) + 0.1*tan(pi*(rand(nnz(bad),1) - 0.5));  bad = Fm <= 0;
    end
    Fm  = min(Fm, 1);
    npb = max(2, round(pbr*N));
    ipb = randi(min(npb,N), N, 1);
    PA  = [X; Arch];  nPA = size(PA,1);
    r1  = randi(N, N, 1);  r2 = randi(nPA, N, 1);
    for i = 1:N
        while r1(i) == i,                    r1(i) = randi(N);   end
        while r2(i) == i || r2(i) == r1(i),  r2(i) = randi(nPA); end
    end
    Vm = X + Fm.*(X(ipb,:) - X) + Fm.*(X(r1,:) - PA(r2,:));
    Lb = repmat(lb, N, 1);  Ub = repmat(ub, N, 1);        % midpoint bound repair
    lo = Vm < Lb;  hi = Vm > Ub;
    Vm(lo) = 0.5*(Lb(lo) + X(lo));  Vm(hi) = 0.5*(Ub(hi) + X(hi));
    jr = randi(D, N, 1);  mask = rand(N,D) < CR;  mask(sub2ind([N D], (1:N)', jr)) = true;
    U  = X;  U(mask) = Vm(mask);
    FU = fun(U);  nfe = nfe + N;
    succ = FU < F;  keep = FU <= F;
    if any(succ)
        df = F(succ) - FU(succ);  w = df/sum(df);
        scr = CR(succ);  sf = Fm(succ);
        MF(k) = sum(w.*sf.^2)/sum(w.*sf);
        if MCR(k) < 0 || max(scr) == 0
            MCR(k) = -1;
        else
            MCR(k) = sum(w.*scr.^2)/sum(w.*scr);
        end
        k = mod(k, H) + 1;
        Arch = [Arch; X(succ,:)];                         %#ok<AGROW>
    end
    X(keep,:) = U(keep,:);  F(keep) = FU(keep);
    [fb, ib] = min(F);
    if fb < fg, fg = fb; G = X(ib,:); end
    hist(end+1) = fg; %#ok<AGROW>
    Nn = max(round((Nmin - N0)/o.maxNFE*nfe + N0), Nmin); % linear population reduction
    if Nn < N
        [F, ord] = sort(F);  X = X(ord(1:Nn),:);  F = F(1:Nn);  N = Nn;
    end
    cap = max(round(arate*N), 1);
    if size(Arch,1) > cap, Arch = Arch(randperm(size(Arch,1), cap), :); end
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
