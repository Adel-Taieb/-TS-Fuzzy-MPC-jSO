function o = default_mpc_options(P)
%DEFAULT_MPC_OPTIONS  Tuning of the MIMO AFMPC (all weights in normalised units).
o.Np = 20;  o.Nu = 3;  o.m = 2;
o.Qvec = [1 1];                 % tracking weights on (h1-r1)/ys, (h2-r2)/ys
o.Rvec = [0.02 0.02];           % increment weights on du/us
o.umin = [P.Vmin P.Vmin];  o.umax = [P.Vmax P.Vmax];
o.dumin = -P.dVmax*[1 1];  o.dumax = P.dVmax*[1 1];
o.ymin = 0;  o.ymax = P.hmax;  o.pen_w = 1e3;
o.alpha_ref = 0.9;              % first-order reference trajectory  r_j = r + (y-r)*alpha^j
o.maxNFE = 800;  o.Npop = 30;   % common optimiser budget (fair comparison)
o.terminal = false;             % dual-mode + terminal cost/set (needs YALMIP, see lmi_terminal_design)
o.adapt = true;                 % online RLS adaptation
o.noise = P.sigma_meas;
end
