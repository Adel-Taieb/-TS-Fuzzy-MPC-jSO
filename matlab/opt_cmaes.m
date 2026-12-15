function out = opt_cmaes(fun, lb, ub, opts)
%OPT_CMAES  (mu/mu_w, lambda)-CMA-ES (Hansen & Ostermeier 2001) with IPOP restarts (Auger & Hansen 2005):
%   the population size doubles at every restart.  Default parameters follow Hansen's tutorial
%   (arXiv:1604.00772).  Box constraints: candidates are evaluated at their projection on [lb,ub] and a
%   quadratic penalty on the distance to the box is added to the RANKING value only.
%   Options: opts.lambda (initial population size, default 4+floor(3 ln D)); opts.X0(1,:) = warm-start mean
%   (first run only, with a smaller initial step size).
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  lb = lb(:)';  ub = ub(:)';  rg = ub - lb;
lam0 = 4 + floor(3*log(D));
if isfield(o,'lambda') && ~isempty(o.lambda), lam0 = o.lambda; end
lam = max(lam0, 4);  nfe = 0;  fg = inf;  G = lb + rg.*rand(1,D);  hist = [];  t0 = tic;  irun = 0;
while nfe + lam <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
    irun = irun + 1;
    if irun == 1 && ~isempty(o.X0)
        xmean = min(max(o.X0(1,:), lb), ub);  sigma = 0.1*mean(rg);
    else
        xmean = lb + rg.*rand(1,D);           sigma = 0.3*mean(rg);
    end
    mu = floor(lam/2);
    w  = log(mu + 0.5) - log((1:mu)');  w = w/sum(w);  mueff = 1/sum(w.^2);
    cc = (4 + mueff/D)/(D + 4 + 2*mueff/D);
    cs = (mueff + 2)/(D + mueff + 5);
    c1 = 2/((D + 1.3)^2 + mueff);
    cmu = min(1 - c1, 2*(mueff - 2 + 1/mueff)/((D + 2)^2 + mueff));
    damps = 1 + 2*max(0, sqrt((mueff - 1)/(D + 1)) - 1) + cs;
    chiN  = sqrt(D)*(1 - 1/(4*D) + 1/(21*D^2));
    pc = zeros(1,D);  ps = zeros(1,D);  B = eye(D);  dg = ones(1,D);  C = eye(D);
    gen = 0;  eigen_gen = 0;  fh = [];
    while nfe + lam <= o.maxNFE && toc(t0) < o.tmax && fg > o.ftol
        gen = gen + 1;
        arz  = randn(lam, D);
        ary  = (arz.*dg)*B';
        arx  = xmean + sigma*ary;
        arxr = min(max(arx, lb), ub);
        f    = fun(arxr);  nfe = nfe + lam;
        f(~isfinite(f)) = 1e30;                                           % guard against NaN/Inf costs
        pw   = max(1, median(abs(f)));
        fp   = f + pw*sum(((arx - arxr)./rg).^2, 2);
        [fb, ib] = min(f);
        if fb < fg, fg = fb; G = arxr(ib,:); end
        hist(end+1) = fg; %#ok<AGROW>
        [~, idx] = sort(fp);  sel = idx(1:mu);
        xold  = xmean;
        xmean = w'*arx(sel,:);
        zmean = w'*arz(sel,:);
        ps = (1 - cs)*ps + sqrt(cs*(2 - cs)*mueff)*(B*zmean')';
        hsig = norm(ps)/sqrt(1 - (1 - cs)^(2*gen))/chiN < 1.4 + 2/(D + 1);
        pc = (1 - cc)*pc + hsig*sqrt(cc*(2 - cc)*mueff)*(xmean - xold)/sigma;
        art = (arx(sel,:) - xold)/sigma;
        C = (1 - c1 - cmu)*C + c1*(pc'*pc + (1 - hsig)*cc*(2 - cc)*C) + cmu*(art'*(w.*art));
        sigma = sigma*exp((cs/damps)*(norm(ps)/chiN - 1));
        if gen - eigen_gen > 1/(c1 + cmu)/D/10
            eigen_gen = gen;
            C = triu(C) + triu(C,1)';
            if ~all(isfinite(C(:))), break; end                           % eig() on NaN/Inf can stall for minutes
            [B, E] = eig(C);
            dg = sqrt(max(diag(E), 1e-30))';
        end
        fh(end+1) = fb; %#ok<AGROW>
        nh = 10 + ceil(30*D/lam);
        if sigma*max(dg) < 1e-14*mean(rg),                    break; end   % step size collapsed
        if max(dg)/min(dg) > 1e7,                              break; end   % cond(C) > 1e14
        if numel(fh) > nh && (max(fh(end-nh+1:end)) - min(fh(end-nh+1:end))) < 1e-12, break; end
        if ~isfinite(sigma) || sigma > 1e6*mean(rg) || ~all(isfinite(xmean)), break; end
    end
    lam = min(2*lam, 64*lam0);                                            % IPOP (population capped)
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
