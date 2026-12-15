function SE = run_sensitivity(nRuns, Tend, scen)
%RUN_SENSITIVITY  One-at-a-time sensitivity of the MIMO AFMPC (solver: L-SHADE-PSOCS, warm start).
%   Varies, around the default tuning (Rvec=0.02, Nu=3, Np=20, NFE=800, c=4), one parameter at a time:
%       R   : increment weight  Rvec = [r r]   in {0.02 0.05 0.1 0.2}
%       Nu  : control horizon                  in {2 3 5}
%       Np  : prediction horizon               in {10 20 30}
%       NFE : optimiser budget per step        in {200 400 800 1600}
%       c   : number of TS rules (1 = linear)  in {1 2 4 6}
%   Per configuration, scenarios scen (default S1 and S3) and nRuns paired noise seeds:
%   IAE (both outputs), RMSI, Tc median / 95th percentile.  Writes sensitivity.mat and
%   paper/results/tab_sensitivity.tex.   Usage:  SE = run_sensitivity(5, 600);   (about 2-3 h for 5 seeds)
%   Quick check: SE = run_sensitivity(1, 200, 1);
if nargin < 1, nRuns = 5; end
if nargin < 2, Tend = 600; end
if nargin < 3, scen = [1 3]; end
addpath(fileparts(mfilename('fullpath')));
P = threetank_params();
[y, u] = gen_ident_data(P, 3000, 11);
cs = [1 2 4 6];
mdl = cell(1, numel(cs));
for i = 1:numel(cs)
    mdl{i} = ts_identify_offline(y, u, struct('c', cs(i), 'useGK', cs(i) > 1));
end
Rg = optimizer_registry();  solver = Rg{end,2};
S  = make_scenarios(Tend);
C  = {};                                                  % name, group, value, setter
for v = [0.02 0.05 0.1 0.2], C(end+1,:) = {sprintf('R = %.2f', v), 'R',  v, @(mo) setR(mo, v)};   end %#ok<AGROW>
for v = [2 3 5],             C(end+1,:) = {sprintf('Nu = %d', v),  'Nu', v, @(mo) setf(mo, 'Nu', v)}; end %#ok<AGROW>
for v = [10 20 30],          C(end+1,:) = {sprintf('Np = %d', v),  'Np', v, @(mo) setf(mo, 'Np', v)}; end %#ok<AGROW>
for v = [200 400 800 1600],  C(end+1,:) = {sprintf('NFE = %d', v), 'NFE', v, @(mo) setf(mo, 'maxNFE', v)}; end %#ok<AGROW>
for v = cs,                  C(end+1,:) = {sprintf('c = %d', v),   'c',  v, @(mo) mo}; end %#ok<AGROW>
nc = size(C,1);  ns = numel(scen);
SE.names = C(:,1)';  SE.group = C(:,2)';  SE.value = cell2mat(C(:,3))';  SE.scen = {S(scen).name};  SE.nRuns = nRuns;
SE.IAE = nan(nc, ns, nRuns);  SE.RMSI = SE.IAE;  SE.Tmed = SE.IAE;  SE.Tp95 = SE.IAE;
for k = 1:nc
    mo = C{k,4}(default_mpc_options(P));
    m0 = mdl{3};                                          % c = 4 by default
    if strcmp(C{k,2}, 'c'), m0 = mdl{find(cs == C{k,3}, 1)}; end
    for si = 1:ns
        s = scen(si);
        for r = 1:nRuns
            fprintf('[sens %s] %s run %d/%d\n', C{k,1}, S(s).name, r, nRuns);
            R  = run_closed_loop(m0, P, S(s), solver, C{k,1}, true, mo, 1000*s + r, []);
            mt = closed_loop_metrics(R, S(s), P.Ts);
            SE.IAE(k,si,r) = sum(mt.IAE);  SE.RMSI(k,si,r) = mean(mt.RMSI);
            SE.Tmed(k,si,r) = median(R.Tc);  SE.Tp95(k,si,r) = mt.Tc_p95;
        end
    end
end
save(fullfile(fileparts(mfilename('fullpath')), 'sensitivity.mat'), 'SE');
export_sensitivity(SE);
end

function mo = setR(mo, v), mo.Rvec = [v v]; end
function mo = setf(mo, f, v), mo.(f) = v; end
