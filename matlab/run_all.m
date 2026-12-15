%% RUN_ALL  End-to-end pipeline: identification -> validation -> benchmark -> closed-loop MPC -> LaTeX tables.
%  Requirements: MATLAB R2016b+ (implicit expansion). Optional: Statistics Toolbox (ranksum),
%  Optimization Toolbox (fmincon reference), YALMIP + SDP solver (terminal ingredients), cec17_func.mex.
%  Set QUICK = true for a fast smoke test (few runs / short horizon).
clear; clc;
QUICK = true;
addpath(fileparts(mfilename('fullpath')));
rng(1);
P = threetank_params();

%% 1) Identification (C1)
[y, u]   = gen_ident_data(P, 3000, 11);
[yv, uv] = gen_ident_data(P, 1500, 12);
[mdl_gk,  info_gk ] = ts_identify_offline(y, u, struct('c',4,'useGK',true));
[mdl_fcm, info_fcm] = ts_identify_offline(y, u, struct('c',4,'useGK',false));
[mdl_lin, info_lin] = ts_identify_offline(y, u, struct('c',1,'useGK',false));
Np = 20;
rv = struct('GK', validate_ts_model(mdl_gk,  yv, uv, Np), ...
            'FCM', validate_ts_model(mdl_fcm, yv, uv, Np), ...
            'LIN', validate_ts_model(mdl_lin, yv, uv, Np));
fprintf('Validation RMSE [mm] at horizon 1/10/20 (h1,h2):\n');
for nm = fieldnames(rv)'
    r = 1e3*rv.(nm{1});  fprintf('  %-4s : %.2f %.2f | %.2f %.2f | %.2f %.2f\n', nm{1}, r(1,:), r(10,:), r(20,:));
end
mdl = mdl_gk;

%% 2) Optimiser benchmark (C3)
if QUICK, B = run_benchmark([10], 5, 300); else, B = run_benchmark([10 30], 25, 2000); end

%% 3) Closed-loop MPC comparison (C2, C3)
%  Optional terminal ingredients (C4):  needs YALMIP
term = [];
% try
%   ur = ts_equilibrium_input(mdl, [0.2 0.15]);  udev = min(9-ur, ur-0)/mdl.us;
%   mo = default_mpc_options(P);  term = lmi_terminal_design(mdl, mo.Qvec, mo.Rvec, udev, mo.dumax/mdl.us);
% catch ME, warning('LMI design skipped: %s', ME.message); end
if QUICK, RES = run_mpc_comparison(mdl, P, 2, 300, term); else, RES = run_mpc_comparison(mdl, P, 10, 600, term); end

%% 4) Export for the paper
export_tables(B, RES);
for s = 1:numel(RES.scen), plot_closed_loop(RES, s); end
save(fullfile(fileparts(mfilename('fullpath')), 'results.mat'), 'B', 'RES', 'rv', 'mdl', 'P');
