function out = opt_jso(fun, lb, ub, opts)
%OPT_JSO  jSO (Brest, Maucec, Boskovic, CEC 2017; 2nd place at CEC 2017): iL-SHADE with a weighted
%   current-to-pbest-w/1 mutation, time-varying p, F/CR clipping rules, memory with a fixed last cell
%   (0.9), memory update by averaging, archive rate 1 and linear population reduction.
%   Re-implementation from the published description: the numerical constants below follow the paper
%   as recalled by the authors of this code; CHECK them against the official jSO code (CEC 2017
%   archive) before reporting final results.  Initial population: opts.N (paper: 25*ln(D)*sqrt(D)).
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  lb = lb(:)';  ub = ub(:)';
pdec = isfield(opts,'pDecreasing') && opts.pDecreasing;   % direction of p: the jSO paper is inconsistent (Eq. 1 increasing, text decreasing)
N0 = o.N;  Nmin = min(4, N0);  H = 5;  pmax = 0.25;  pmin = pmax/2;  arate = 1.0;
MF = 0.3*ones(H,1);  MCR = 0.8*ones(H,1);  MF(H) = 0.9;  MCR(H) = 0.9;  k = 1;
X = init_pop(lb, ub, N0, o.X0);  F = fun(X);  nfe = N0;  N = N0;
Arch = zeros(0,D);
[fg, ig] = min(F);  G = X(ig,:);  hist = fg;  t0 = tic;
while nfe + N <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    frac = nfe/o.maxNFE;
    [F, ord] = sort(F);  X = X(ord,:);
    r  = randi(H, N, 1);
    CR = MCR(r) + 0.1*randn(N,1);
    CR(MCR(r) < 0) = 0;
    CR = min(max(CR, 0), 1);
    if frac < 0.25,     CR = max(CR, 0.7);
    elseif frac < 0.5,  CR = max(CR, 0.6);
    end
    Fm = MF(r) + 0.1*tan(pi*(rand(N,1) - 0.5));
    bad = Fm <= 0;
    while any(bad)
        Fm(bad) = MF(r(bad)) + 0.1*tan(pi*(rand(nnz(bad),1) - 0.5));  bad = Fm <= 0;
    end
    Fm = min(Fm, 1);
    if frac < 0.6, Fm(Fm > 0.7) = 0.7; end
    if frac < 0.2,     Fw = 0.7*Fm;
    elseif frac < 0.4, Fw = 0.8*Fm;
    else               Fw = 1.2*Fm;
    end
    if pdec, p = pmax - (pmax - pmin)*frac;   % text of the jSO paper (Sec. IV) and Boost reimplementation
    else,    p = pmin + (pmax - pmin)*frac;   % Eq. (1) of the jSO paper (default)
    end
    npb = max(2, round(p*N));
    ipb = randi(min(npb,N), N, 1);
    PA  = [X; Arch];  nPA = size(PA,1);
    r1  = randi(N, N, 1);  r2 = randi(nPA, N, 1);
    for i = 1:N
        while r1(i) == i,                    r1(i) = randi(N);   end
        while r2(i) == i || r2(i) == r1(i),  r2(i) = randi(nPA); end
    end
    Vm = X + Fw.*(X(ipb,:) - X) + Fm.*(X(r1,:) - PA(r2,:));
    Lb = repmat(lb, N, 1);  Ub = repmat(ub, N, 1);
    lo = Vm < Lb;  hi = Vm > Ub;
    Vm(lo) = 0.5*(Lb(lo) + X(lo));  Vm(hi) = 0.5*(Ub(hi) + X(hi));
    jr = randi(D, N, 1);  mask = rand(N,D) < CR;  mask(sub2ind([N D], (1:N)', jr)) = true;
    U  = X;  U(mask) = Vm(mask);
    FU = fun(U);  nfe = nfe + N;
    succ = FU < F;  keep = FU <= F;
    if any(succ)
        df = F(succ) - FU(succ);  w = df/sum(df);
        scr = CR(succ);  sf = Fm(succ);
        MF(k) = 0.5*(MF(k) + sum(w.*sf.^2)/sum(w.*sf));
        if MCR(k) < 0 || max(scr) == 0
            MCR(k) = -1;
        else
            MCR(k) = 0.5*(MCR(k) + sum(w.*scr.^2)/sum(w.*scr));
        end
        k = mod(k, H-1) + 1;                              % last memory cell stays fixed
        Arch = [Arch; X(succ,:)];                         %#ok<AGROW>
    end
    X(keep,:) = U(keep,:);  F(keep) = FU(keep);
    [fb, ib] = min(F);
    if fb < fg, fg = fb; G = X(ib,:); end
    hist(end+1) = fg; %#ok<AGROW>
    Nn = max(round((Nmin - N0)/o.maxNFE*nfe + N0), Nmin);
    if Nn < N
        [F, ord] = sort(F);  X = X(ord(1:Nn),:);  F = F(1:Nn);  N = Nn;
    end
    cap = max(round(arate*N), 1);
    if size(Arch,1) > cap, Arch = Arch(randperm(size(Arch,1), cap), :); end
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
