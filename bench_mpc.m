function R = bench_mpc(mdl0, scen, optname, warm, Tend, adapt)
%BENCH_MPC  Experiment E3: real-time adaptive TS-fuzzy MIMO MPC on the bench (or on the simulator if C.mode='sim').
%   mdl0    : TS model identified on bench data (ts_identify_offline on bench_ident 'train' file)
%   scen    : 1,2,3 -> reference of make_scenarios (S3 leak/pump drift must be applied by hand: open a valve of T1 at t=250 s,
%             and lower the supply of P1 at t=400 s; the code only logs the instants), or a Tend x 2 reference matrix
%   optname : 'LSHADE-PSOCS' | 'CS' | 'PSO' | 'PSOCS' | 'CMA-ES' | 'jSO' ... (names of optimizer_registry)
%   warm    : true/false warm start;  adapt : true/false online RLS (default true)
%   Real-time rule: the optimiser budget (maxNFE=800) takes 0.03-0.3 s on a PC, Ts = 1 s. If the computing time exceeds
%   0.8*Ts the NFE is halved for the next step (logged in R.NFEcap).
if nargin < 5 || isempty(Tend), Tend = 600; end
if nargin < 6, adapt = true; end
C = bench_config();  P = threetank_params();  mo = default_mpc_options(P);  mo.adapt = adapt;
if isscalar(scen), S = make_scenarios(Tend); sc = S(scen); else, sc.ref = scen; end
Tend = size(sc.ref,1);  m = 2;  Nu = mo.Nu;  Np = mo.Np;  D = m*Nu;
reg = optimizer_registry();  row = find(strcmp(reg(:,1), optname), 1);  assert(~isempty(row), 'unknown optimizer');
optfun = reg{row,2};
io = bench_io(C, P);  cleaner = onCleanup(@() io.close());
mdl = mdl0;  Y = zeros(Tend,3);  U = zeros(Tend,2);  Tc = zeros(Tend,1);  NFE = zeros(Tend,1);  NFEcap = zeros(Tend,1);
lb = repmat(mo.dumin, 1, Nu);  ub = repmat(mo.dumax, 1, Nu);  prev = zeros(1,D);  dlast = zeros(1,m);
% --- bring the tanks to the first reference with an open-loop equilibrium voltage, 4 min
u0 = min(max(ts_equilibrium_input(mdl, sc.ref(1,:)), mo.umin), mo.umax);
fprintf('Pre-fill at V=[%.2f %.2f] for 240 s...\n', u0);
t0 = tic;  for k = 1:240, io.write(u0); while toc(t0) < k, pause(0.005); end, end
maxnfe = mo.maxNFE;  t0 = tic;
for k = 1:Tend
    h = io.read();  y = h(1:2);  Y(k,:) = h;
    if any(h > C.hstop), io.write([0 0]); error('Safety stop: level %.3f m at k=%d', max(h), k); end
    if adapt && k >= 3
        Yh = [Y(k-1,1) Y(k-2,1) Y(k-1,2) Y(k-2,2)];  Uh = [U(k-1,1) U(k-2,1) U(k-1,2) U(k-2,2)];
        mdl = ts_rls_update(mdl, Yh, Uh, Y(k-1,1:2), y);
    end
    if k == 1, y_1 = y; u_1 = u0; else, y_1 = Y(k-1,1:2); u_1 = U(k-1,:); end
    r = sc.ref(k,:);  j = (1:Np)';  ref = r + (y - r).*(mo.alpha_ref.^j);
    ctx = struct('mdl',mdl,'y0',y,'y_1',y_1,'u_1',u_1,'ref',ref,'Np',Np,'Nu',Nu,'m',m, ...
        'Qvec',mo.Qvec,'Rvec',mo.Rvec,'umin',mo.umin,'umax',mo.umax,'dumin',mo.dumin,'dumax',mo.dumax, ...
        'ymin',mo.ymin,'ymax',mo.ymax,'pen_w',mo.pen_w);
    oo = struct('N', mo.Npop, 'maxNFE', maxnfe, 'u_1', u_1, 'umin', mo.umin, 'umax', mo.umax, 'm', m);
    if warm
        Xs = [prev(m+1:end), dlast];  sg = 0.1*(mo.dumax - mo.dumin)/2;
        oo.X0 = [Xs; zeros(1,D); Xs + repmat(sg,1,Nu).*randn(5,D)];
    end
    tc = tic;  out = optfun(@(X) mpc_cost(X, ctx), lb, ub, oo);  Tc(k) = toc(tc);
    NFE(k) = out.nfe;  NFEcap(k) = maxnfe;  prev = out.x;
    if Tc(k) > 0.8*P.Ts, maxnfe = max(100, round(maxnfe/2)); end
    u = min(max(u_1 + out.x(1:m), mo.umin), mo.umax);  U(k,:) = u;
    io.write(u);
    if k == 250 && isscalar(scen) && scen == 3, fprintf('\n>>> t=250 s : OPEN the leak valve of T1 now <<<\n'); end
    if k == 400 && isscalar(scen) && scen == 3, fprintf('\n>>> t=400 s : REDUCE pump P1 supply (-15%% flow) now <<<\n'); end
    while toc(t0) < k*P.Ts, pause(0.002); end
    if mod(k,50) == 0, fprintf('k=%d  y=[%.3f %.3f] r=[%.3f %.3f] Tc=%.0f ms\n', k, y, r, 1e3*Tc(k)); end
end
io.write([0 0]);
R = struct('Y',Y,'U',U,'Tc',Tc,'NFE',NFE,'NFEcap',NFEcap,'ref',sc.ref,'name',optname,'warm',warm,'adapt',adapt,'mdl',mdl,'scen',scen);
bench_log(sprintf('mpc_%s_S%d', strrep(optname,'-',''), isscalar(scen)*scen), R);
iae = sum(abs(Y(:,1)-sc.ref(:,1))) + sum(abs(Y(:,2)-sc.ref(:,2)));
fprintf('IAE=%.2f  Tc median=%.0f ms  p95=%.0f ms\n', iae, 1e3*median(Tc), 1e3*prctile(Tc,95));
end
