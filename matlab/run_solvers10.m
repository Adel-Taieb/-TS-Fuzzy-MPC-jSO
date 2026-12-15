%% RUN_SOLVERS10  Solver comparison in closed loop with 10 noise seeds, one scenario at a time (checkpointed).
%  Usage:  run_solvers10          -> S1, S2 and S3 in turn, saving mpc10_S<s>.mat after each scenario
%          run_solvers10(2)       -> only S2 (useful to split the work over several sessions / computers)
%  The SQP reference is excluded (it fails in S2 and is slow).  The seeds 1000*s+r are the same as in the
%  3-seed run, so the first three seeds reproduce it.  Keep the computer awake (sleep corrupts T_c).
%  Expected time: roughly 2-3 h per scenario for 12 methods x 10 seeds x 600 s.
function run_solvers10(scen)
if nargin < 1, scen = 1:3; end
addpath(fileparts(mfilename('fullpath')));
P = threetank_params();
[y, u] = gen_ident_data(P, 3000, 11);
mdl = ts_identify_offline(y, u, struct('c',4,'useGK',true));
for s = scen
    RES = run_mpc_comparison(mdl, P, 10, 600, [], s, false); %#ok<NASGU>
    save(fullfile(fileparts(mfilename('fullpath')), sprintf('mpc10_S%d.mat', s)), 'RES');
    fprintf('saved mpc10_S%d.mat\n', s);
end
end
