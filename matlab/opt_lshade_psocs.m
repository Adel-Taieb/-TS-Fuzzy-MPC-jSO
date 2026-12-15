function out = opt_lshade_psocs(fun, lb, ub, opts)
%OPT_LSHADE_PSOCS  Proposed hybrid optimiser (contribution C3).
%   Global exploration : L-SHADE (current-to-pbest/1/bin, external archive, success-history
%                        adaptation of F and CR, linear population-size reduction).
%   Local exploitation : the top 'elite' fraction of the population is updated with the PSOCS rule
%                        (Levy walk + social terms) whose Levy weight delta decays linearly.
%   Real-time features : warm start (opts.X0), opposition-based restart of the worst half on
%                        stagnation, hard budgets on evaluations (maxNFE) and wall-clock (tmax).
%   The incumbent is never lost (greedy selection + elitism), so the returned cost is <= the cost
%   of the best warm-start individual (monotone decrease w.r.t. the shifted previous solution).
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  N0 = o.N;  Nmin = min(o.Nmin, N0);  H = o.H;
clipb = @(Z) min(max(Z, lb), ub);

X = init_pop(lb, ub, N0, o.X0);  F = fun(X);  nfe = N0;
if o.obl && nfe + N0 <= o.maxNFE                         % opposition-based initialisation
    Xo = clipb(lb + ub - X);  Fo = fun(Xo);  nfe = nfe + N0;
    XA = [X; Xo];  FA = [F; Fo];  [~, ix] = sort(FA);  ix = ix(1:N0);
    X = XA(ix,:);  F = FA(ix);
end
MF = 0.5*ones(H,1);  MCR = 0.5*ones(H,1);  kmem = 1;
Arch = zeros(0,D);   N = N0;
[fg, ig] = min(F);  G = X(ig,:);  hist = fg;  stag = 0;  t0 = tic;

while nfe + N <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    [F, ord] = sort(F);  X = X(ord,:);                    % best first
    % ---- parameter sampling (success-history) ----
    r  = randi(H, N, 1);
    CR = min(max(MCR(r) + 0.1*randn(N,1), 0), 1);
    Fm = MF(r) + 0.1*tan(pi*(rand(N,1) - 0.5));
    bad = Fm <= 0;
    while any(bad)
        Fm(bad) = MF(r(bad)) + 0.1*tan(pi*(rand(nnz(bad),1) - 0.5));  bad = Fm <= 0;
    end
    Fm = min(Fm, 1);
    % ---- current-to-pbest/1 mutation with archive ----
    pmin = 2/N;  p = pmin + rand(N,1)*max(0.2 - pmin, 0);
    npb  = max(2, round(p*N));  ipb = min(ceil(rand(N,1).*npb), N);
    PA   = [X; Arch];  nPA = size(PA,1);
    r1 = randi(N, N, 1);  r2 = randi(nPA, N, 1);
    for i = 1:N
        while r1(i) == i,                    r1(i) = randi(N);   end
        while r2(i) == i || r2(i) == r1(i),  r2(i) = randi(nPA); end
    end
    Vm = X + Fm.*(X(ipb,:) - X) + Fm.*(X(r1,:) - PA(r2,:));
    Lb = repmat(lb, N, 1);  Ub = repmat(ub, N, 1);        % midpoint bound handling
    lo = Vm < Lb;  hi = Vm > Ub;
    Vm(lo) = 0.5*(Lb(lo) + X(lo));  Vm(hi) = 0.5*(Ub(hi) + X(hi));
    % ---- binomial crossover ----
    jr   = randi(D, N, 1);  mask = rand(N,D) < CR;  mask(sub2ind([N D], (1:N)', jr)) = true;
    U    = X;  U(mask) = Vm(mask);
    % ---- PSOCS exploitation for the elite subset ----
    ne    = max(1, ceil(o.elite*N));  isDE = true(N,1);  isDE(1:ne) = false;
    frac  = nfe/o.maxNFE;
    delta = o.delta + (o.delta_end - o.delta)*frac;       % decaying Levy weight
    Gb    = X(1,:);
    Pb    = X(randi(ne, ne, 1), :);                       % elite individual as Pbest proxy
    Xe    = X(1:ne,:);
    loc   = 0.02*(1 - frac)^2*(ub - lb);                  % small decaying local Gaussian term
    Ue = Xe + delta*0.01*levy_step(ne,D,o.beta).*(Xe - Gb).*randn(ne,D) ...
            + (1-delta)*(rand(ne,D).*(Pb - Xe) + rand(ne,D).*(Gb - Xe)) ...
            + delta*loc.*randn(ne,D);
    U(1:ne,:) = clipb(Ue);
    % ---- evaluation and selection ----
    FU  = fun(U);  nfe = nfe + N;
    imp = FU < F;  eqq = FU == F;  succ = imp & isDE;
    if any(succ)
        dfw = F(succ) - FU(succ);  wgt = dfw/sum(dfw);
        MF(kmem)  = sum(wgt.*Fm(succ).^2)/sum(wgt.*Fm(succ));
        MCR(kmem) = sum(wgt.*CR(succ));
        kmem = mod(kmem, H) + 1;
    end
    Arch = [Arch; X(imp,:)];                              %#ok<AGROW>
    cap  = max(round(o.arate*N), 1);
    if size(Arch,1) > cap, Arch = Arch(randperm(size(Arch,1), cap), :); end
    ch = imp | eqq;  X(ch,:) = U(ch,:);  F(ch) = FU(ch);
    [fb, ib] = min(F);
    if fb < fg - 1e-12, fg = fb; G = X(ib,:); stag = 0; else, stag = stag + 1; end
    hist(end+1) = fg; %#ok<AGROW>
    % ---- opposition-based escape on stagnation ----
    nh = floor(N/2);
    if o.obl && stag >= o.stagGen && nh >= 1 && nfe + nh <= o.maxNFE
        [~, od] = sort(F, 'descend');  iw = od(1:nh);
        Xo = clipb(lb + ub - X(iw,:));  Fo = fun(Xo);  nfe = nfe + nh;
        bt = Fo < F(iw);  X(iw(bt),:) = Xo(bt,:);  F(iw(bt)) = Fo(bt);  stag = 0;
        [fb, ib] = min(F);  if fb < fg, fg = fb; G = X(ib,:); end
    end
    % ---- linear population-size reduction ----
    Nn = max(round((Nmin - N0)/o.maxNFE*nfe + N0), Nmin);
    if Nn < N
        [F, ord] = sort(F);  X = X(ord(1:Nn),:);  F = F(1:Nn);  N = Nn;
        cap = max(round(o.arate*N), 1);
        if size(Arch,1) > cap, Arch = Arch(randperm(size(Arch,1), cap), :); end
    end
end
[fb, ib] = min(F);  if fb <= fg, fg = fb; G = X(ib,:); end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
