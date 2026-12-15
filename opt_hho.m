function out = opt_hho(fun, lb, ub, opts)
%OPT_HHO  Harris Hawks Optimization (Heidari et al., Future Gener. Comput. Syst. 2019): the most cited
%   metaheuristic of 2019-2024 in the survey of Dokeroglu et al. (arXiv:2501.14769).  Included as a
%   "popular recent method" baseline.  Evaluations are counted exactly (rapid-dive moves cost 1-2 each);
%   the generation is skipped when its worst-case cost would exceed the budget.
if nargin < 4, opts = struct(); end
o = opt_defaults(opts);  D = numel(lb);  lb = lb(:)';  ub = ub(:)';  N = o.N;
X = init_pop(lb, ub, N, o.X0);  F = fun(X);  nfe = N;
[fg, ig] = min(F);  G = X(ig,:);  hist = fg;  t0 = tic;
while toc(t0) < o.tmax && fg > o.ftol
    E1 = 2*(1 - nfe/o.maxNFE);
    E  = E1*(2*rand(N,1) - 1);  aE = abs(E);
    q  = rand(N,1);  r = rand(N,1);  J = 2*(1 - rand(N,1));
    Xm = mean(X, 1);
    ex = aE >= 1;                                   % exploration
    e1 = ex & q >= 0.5;  e2 = ex & q < 0.5;
    sb = ~ex & r >= 0.5 & aE >= 0.5;                % soft besiege
    hb = ~ex & r >= 0.5 & aE < 0.5;                 % hard besiege
    dv = ~ex & r < 0.5;                             % progressive rapid dives
    uncond = ex | sb | hb;
    if nfe + nnz(uncond) + 2*nnz(dv) > o.maxNFE, break; end
    Xn = X;
    Xr = X(randi(N, N, 1), :);
    n1 = nnz(e1);  n2 = nnz(e2);
    Xn(e1,:) = Xr(e1,:) - rand(n1,1).*abs(Xr(e1,:) - 2*rand(n1,1).*X(e1,:));
    Xn(e2,:) = (G - Xm) - rand(n2,1).*(lb + rand(n2,1).*(ub - lb));
    Xn(sb,:) = (G - X(sb,:)) - E(sb).*abs(J(sb).*G - X(sb,:));
    Xn(hb,:) = G - E(hb).*abs(G - X(hb,:));
    Xn = min(max(Xn, lb), ub);
    if any(uncond)
        Fn = fun(Xn(uncond,:));  nfe = nfe + nnz(uncond);
        X(uncond,:) = Xn(uncond,:);  F(uncond) = Fn;
    end
    id = find(dv);
    if ~isempty(id)
        Xd = X(id,:);  Ed = E(id);  Jd = J(id);  nd = numel(id);
        big = aE(id) >= 0.5;
        Y = G - Ed.*abs(Jd.*G - Xd);
        sm = find(~big);                            % numeric index: never a 0x0 empty on a scalar
        if ~isempty(sm)
            Y(sm,:) = G - Ed(sm).*abs(Jd(sm).*G - Xm);
        end
        Y = min(max(Y, lb), ub);
        FY = fun(Y);  nfe = nfe + nd;
        ok = FY < F(id);
        X(id(ok),:) = Y(ok,:);  F(id(ok)) = FY(ok);
        nk = find(~ok);
        if ~isempty(nk)
            Z = Y(nk,:) + rand(numel(nk),D).*(0.01*levy_step(numel(nk), D, 1.5));
            Z = min(max(Z, lb), ub);
            FZ = fun(Z);  nfe = nfe + numel(nk);
            ok2 = FZ < F(id(nk));
            sel = id(nk(ok2));
            X(sel,:) = Z(ok2,:);  F(sel) = FZ(ok2);
        end
    end
    [fb, ib] = min(F);
    if fb < fg, fg = fb; G = X(ib,:); end
    hist(end+1) = fg; %#ok<AGROW>
end
out = struct('x', G, 'f', fg, 'nfe', nfe, 'hist', hist);
end
