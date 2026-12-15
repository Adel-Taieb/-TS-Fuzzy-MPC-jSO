%% BENCH_MAIN  Experimental campaign on the real three-tank bench. Run section by section (Ctrl+Enter).
%  FIRST: bench_config.m -> mode='sim' and run everything once as a dry run (checks the whole chain, ~1 h simulated in minutes).
%  THEN : mode='arduino'. Keep the computer awake (no sleep!) and the power plan on "high performance".
%  Safety: hstop = 0.50 m switches the pumps off. Stay next to the bench; keep a cloth/bucket ready.
clear; clc;  addpath(fileparts(mfilename('fullpath')));

%% E0  Sensor check (2 min): fill T1,T2,T3 to a known height with a ruler and compare with io.read()
C = bench_config();  io = bench_io(C);
for i = 1:20, disp(io.read()); pause(1); end      % record: ruler height vs reading, noise std (keep tank still)

%% E1  Static calibration (~60 min)   -> D1.mat/bench_steady_*.mat
D1 = bench_steady();                % 12 voltage pairs, 300 s each
F  = bench_fit_params(D1);          % -> copy cn1, cn2, mu13, mu32, cn3 into threetank_params.m

%% E2  Identification data (50 + 25 min)
Dtr = bench_ident(3000, 11, 'train');
Dva = bench_ident(1500, 12, 'valid');
P = threetank_params();
[mdl, info] = ts_identify_offline(Dtr.y(:,1:2), Dtr.u, struct('c',4,'useGK',true));
[mdl_lin]   = ts_identify_offline(Dtr.y(:,1:2), Dtr.u, struct('c',1,'useGK',false));
rv  = validate_ts_model(mdl,     Dva.y(:,1:2), Dva.u, 20);
rvl = validate_ts_model(mdl_lin, Dva.y(:,1:2), Dva.u, 20);
fprintf('Validation RMSE [mm], TS  h=1/10/20: %.2f %.2f %.2f\n', 1e3*mean(rv([1 10 20],:),2));
fprintf('Validation RMSE [mm], LIN h=1/10/20: %.2f %.2f %.2f\n', 1e3*mean(rvl([1 10 20],:),2));
save bench_model.mat mdl mdl_lin

%% E3  Closed loop, scenario S1 (10 min each).  Order matters: 3 repeats each (for the statistics), tanks refilled in between
load bench_model.mat
for rep = 1:3
    bench_mpc(mdl, 1, 'LSHADE-PSOCS', true,  600, true);
    bench_mpc(mdl, 1, 'CS',           false, 600, true);
    bench_mpc(mdl, 1, 'PSO',          false, 600, true);
    bench_mpc(mdl, 1, 'PSOCS',        false, 600, true);
end

%% E4  Ablation on the bench: frozen model and linear model, S1 and S2 (3 repeats)
for rep = 1:3
    bench_mpc(mdl,     2, 'LSHADE-PSOCS', true, 600, true);     % full (TS + adaptation), S2
    bench_mpc(mdl,     2, 'LSHADE-PSOCS', true, 600, false);    % TS frozen
    bench_mpc(mdl_lin, 2, 'LSHADE-PSOCS', true, 600, true);     % linear + adaptation
end

%% E5  Disturbance S3 (manual): leak valve of T1 at t=250 s, pump-1 supply reduced at t=400 s (messages are printed)
bench_mpc(mdl, 3, 'LSHADE-PSOCS', true, 600, true);
bench_mpc(mdl, 3, 'LSHADE-PSOCS', true, 600, false);
