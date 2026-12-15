function R = run_closed_loop(mdl0, P, sc, optfun, optname, warm, mo, seed, term)
%RUN_CLOSED_LOOP  One closed-loop AFMPC run of the 3-tank plant with a chosen optimiser.
%   optfun : @(fun,lb,ub,opts) -> struct(x,f,nfe,hist);  warm : true -> shifted-solution warm start
%   term   : [] or struct from lmi_terminal_design (P, L, alpha) -> dual-mode + terminal ingredients.
if nargin < 9, term = []; end
rng(seed);
Tend = size(sc.ref,1);  m = mo.m;  Nu = mo.Nu;  Np = mo.Np;  D = m*Nu;
mdl = mdl0;  h = [sc.ref(1,:)'; mean(sc.ref(1,:))];
u0 = ts_equilibrium_input(mdl, sc.ref(1,:));  u0 = min(max(u0, mo.umin), mo.umax);
for s = 1:30, h = threetank_step(h, u0', P, 0); end            % settle near the first reference
Y = zeros(Tend,2);  U = zeros(Tend,2);  Tc = zeros(Tend,1);  NFE = zeros(Tend,1);  Jb = zeros(Tend,1);
lb = repmat(mo.dumin, 1, Nu);  ub = repmat(mo.dumax, 1, Nu);
prev = zeros(1, D);  dlast = zeros(1, m);  Pk = P;
for k = 1:Tend
    y = h(1:2)' + mo.noise*randn(1,2);  Y(k,:) = y;
    if mo.adapt && k >= 3
        Yh = [Y(k-1,1) Y(k-2,1) Y(k-1,2) Y(k-2,2)];
        Uh = [U(k-1,1) U(k-2,1) U(k-1,2) U(k-2,2)];
        mdl = ts_rls_update(mdl, Yh, Uh, Y(k-1,:), y);
    end
    if k == 1, y_1 = y; u_1 = u0; else, y_1 = Y(k-1,:); u_1 = U(k-1,:); end
    r  = sc.ref(k,:);
    j  = (1:Np)';  ref = r + (y - r).*(mo.alpha_ref.^j);        % Np x 2 reference trajectory
    ctx = struct('mdl',mdl,'y0',y,'y_1',y_1,'u_1',u_1,'ref',ref,'Np',Np,'Nu',Nu,'m',m, ...
        'Qvec',mo.Qvec,'Rvec',mo.Rvec,'umin',mo.umin,'umax',mo.umax,'dumin',mo.dumin,'dumax',mo.dumax, ...
        'ymin',mo.ymin,'ymax',mo.ymax,'pen_w',mo.pen_w);
    if ~isempty(term)
        ur = ts_equilibrium_input(mdl, r);
        xr = [r/mdl.ys, r/mdl.ys, ur/mdl.us];
        ctx.term = struct('P', term.P, 'alpha', term.alpha, 'xr', xr);
        ctx.fb   = struct('L', term.L, 'xr', xr, 'ur', ur/mdl.us, 'umin', mo.umin, 'umax', mo.umax);
    end
    oo = struct('N', mo.Npop, 'maxNFE', mo.maxNFE, 'u_1', u_1, 'umin', mo.umin, 'umax', mo.umax, 'm', m);  % last 4 fields: used by opt_fmincon_ref only
    if warm
        Xs = [prev(m+1:end), dlast];                             % shifted previous solution (+ terminal-law move)
        sg = 0.1*(mo.dumax - mo.dumin)/2;
        oo.X0 = [Xs; zeros(1,D); Xs + repmat(sg,1,Nu).*randn(5,D)];
    end
    t0 = tic;
    out = optfun(@(X) mpc_cost(X, ctx), lb, ub, oo);
    Tc(k) = toc(t0);  NFE(k) = out.nfe;  Jb(k) = out.f;
    du  = out.x(1:m);  prev = out.x;
    dlast = zeros(1, m);
    if ~isempty(term)                                           % completion move from the terminal law
        [~, Yq, Uq] = mpc_cost(out.x, ctx);
        if Nu >= 2, ym1 = Yq(1,:,Nu-1); else, ym1 = ctx.y0; end
        xT  = [Yq(1,:,Nu)/mdl.ys, ym1/mdl.ys, Uq(1,:,Nu)/mdl.us];
        unx = ctx.fb.ur + (xT - ctx.fb.xr)*ctx.fb.L';
        dlast = min(max(unx*mdl.us, mo.umin), mo.umax) - Uq(1,:,Nu);
        dlast = min(max(dlast, mo.dumin), mo.dumax);
    end
    u   = min(max(u_1 + du, mo.umin), mo.umax);  U(k,:) = u;
    Pk.kp = P.kp*sc.kpscale(k);
    h = threetank_step(h, u', Pk, sc.leak(k));
end
R = struct('Y',Y,'U',U,'Tc',Tc,'NFE',NFE,'J',Jb,'ref',sc.ref,'name',optname,'mdl',mdl);
end
