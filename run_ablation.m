function AB = run_ablation(nRuns, Tend, scen, vsel, kc)
%RUN_ABLATION  What does each ingredient of the MIMO AFMPC contribute?  (same solver, same seeds, same budget)
%   V1  full          : TS (c=4, GK) + online RLS adaptation, coupled MIMO model   <- proposed
%   V2  no adaptation : same model, parameters frozen after offline identification
%   V3  linear+adapt  : one linear ARX model (c=1) + RLS
%   V4  linear, frozen: one linear ARX model (c=1), frozen
%   V5  decentralised : two SISO TS models (no cross-regressors: y2,u2 absent from output 1 and vice versa),
%                       adaptive; premise still uses both outputs.  Because Q and R are diagonal and the
%                       models are independent, minimising the joint cost equals two separate SISO MPCs.
%   V6  decentralised, frozen (separates the effect of the missing coupling from that of the masked RLS)
%   Solver: LSHADE-PSOCS (warm), budget mo.maxNFE.  Metrics per run: IAE (sum of both channels), RMSI, and for
%   S3 the IAE after the leak (k >= 250).  Paired runs: the same seed (noise) in every variant.
%   Usage:  AB = run_ablation(10, 600);   (about 5 variants x 3 scenarios x nRuns closed loops)
if nargin < 1, nRuns = 10; end
if nargin < 2, Tend = 600; end
if nargin < 3, scen = 1:3; end
if nargin < 4, vsel = []; end
if nargin < 5, kc = 1; end            % coupling multiplier: P.sz = kc * P.sz (strength of the T1-T3-T2 links)          % e.g. vsel = [1 5 6] to run only some variants
addpath(fileparts(mfilename('fullpath')));
P = threetank_params();  P.sz = kc*P.sz;
[y, u] = gen_ident_data(P, 3000, 11);
nth = 9;  c4 = struct('c',4,'useGK',true);
mdl.full = ts_identify_offline(y, u, c4);
mdl.lin  = ts_identify_offline(y, u, struct('c',1,'useGK',false));
mk = true(nth,2);  mk([3 4 7 8],1) = false;  mk([1 2 5 6],2) = false;     % keep bias (row 9) for both
c4d = c4;  c4d.mask = mk;
mdl.dec  = ts_identify_offline(y, u, c4d);
V = {'full (TS+adapt)', mdl.full, true; 'TS, no adaptation', mdl.full, false; ...
     'linear + adapt', mdl.lin, true; 'linear, no adaptation', mdl.lin, false; ...
     'decentralised SISO', mdl.dec, true; 'decentralised, no adaptation', mdl.dec, false};
if ~isempty(vsel), V = V(vsel,:); end
mo0 = default_mpc_options(P);
Rg = optimizer_registry();  solver = Rg{end,2};
S = make_scenarios(Tend);
AB.names = V(:,1)';  AB.scen = {S(scen).name};  AB.nRuns = nRuns;  AB.kc = kc;
nv = size(V,1);  AB.IAE = nan(numel(scen), nv, nRuns);  AB.RMSI = AB.IAE;  AB.IAEd = AB.IAE;  AB.IAE2 = AB.IAE;
for si = 1:numel(scen)
    s = scen(si);
    for q = 1:nv
        mo = mo0;  mo.adapt = V{q,3};
        for r = 1:nRuns
            fprintf('[ablation %s] %s run %d/%d\n', S(s).name, V{q,1}, r, nRuns);
            R  = run_closed_loop(V{q,2}, P, S(s), solver, V{q,1}, true, mo, 1000*s + r, []);
            mt = closed_loop_metrics(R, S(s), P.Ts);
            AB.IAE(si,q,r) = sum(mt.IAE);  AB.RMSI(si,q,r) = mean(mt.RMSI);
            E = abs(R.Y - R.ref);  AB.IAEd(si,q,r) = sum(sum(E(min(250,end):end,:)))*P.Ts;   % after the S3 leak
            AB.IAE2(si,q,r) = mt.IAE(2);
        end
    end
end
fn = 'ablation.mat';  if ~isempty(vsel), fn = 'ablation_sub.mat'; end
if kc ~= 1, fn = sprintf('ablation_kc%g.mat', kc); end
save(fullfile(fileparts(mfilename('fullpath')), fn), 'AB');
if isempty(vsel) && kc == 1, export_ablation(AB); end
end
