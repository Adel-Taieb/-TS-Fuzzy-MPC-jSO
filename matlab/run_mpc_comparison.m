function RES = run_mpc_comparison(mdl0, P, nRuns, Tend, term, scen, useFmincon)
%RUN_MPC_COMPARISON  Monte-Carlo comparison of optimisers inside the same MIMO AFMPC (contribution C3).
%   All optimisers of optimizer_registry() run cold-started with the same budget (mo.maxNFE) and population
%   (mo.Npop).  Warm-started variants (shifted previous solution) are added for the registry rows flagged
%   in column 5 (CMA-ES, jSO, LSHADE-PSOCS) so that the benefit of the warm start can be separated from the
%   benefit of the algorithm itself.  [+ fmincon reference if the Optimization Toolbox is available]
%   RES.metrics{s,m}(run), RES.traj{s,m} (first run), RES.names, RES.scen.
if nargin < 3, nRuns = 5;    end
if nargin < 4, Tend  = 600;  end
if nargin < 5, term  = [];   end
S_all = make_scenarios(Tend);
if nargin < 6 || isempty(scen), scen = 1:numel(S_all); end     % e.g. scen = 2 runs only scenario S2
if nargin < 7, useFmincon = true; end
mo = default_mpc_options(P);
S  = S_all(scen);
Rg = optimizer_registry();
M  = cell(0,3);
for a = 1:size(Rg,1), M(end+1,:) = {Rg{a,1}, Rg{a,2}, false}; end %#ok<AGROW>
for a = 1:size(Rg,1)
    if Rg{a,5}, M(end+1,:) = {[Rg{a,1} ' (warm)'], Rg{a,2}, true}; end %#ok<AGROW>
end
if useFmincon && exist('fmincon','file') == 2
    M(end+1,:) = {'fmincon (ref.)', @opt_fmincon_ref, true};
end
RES.names = M(:,1)';  RES.scen = {S.name};
for s = 1:numel(S)
    for q = 1:size(M,1)
        for r = 1:nRuns
            fprintf('[%s] %s  run %d/%d\n', S(s).name, M{q,1}, r, nRuns);
            R  = run_closed_loop(mdl0, P, S(s), M{q,2}, M{q,1}, M{q,3}, mo, 1000*scen(s) + r, term);
            mt = closed_loop_metrics(R, S(s), P.Ts);
            RES.metrics{s,q}(r) = mt; %#ok<AGROW>
            if r == 1, RES.traj{s,q} = R; end %#ok<AGROW>
        end
    end
end
end
