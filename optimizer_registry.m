function R = optimizer_registry()
%OPTIMIZER_REGISTRY  Single definition of the compared optimisers (used by run_benchmark and
%   run_mpc_comparison).  Columns: name | handle | group | N(D) initial population | warm variant in MPC.
%   Groups:  'baseline'  PSO, CS (the two methods of the original paper)
%            'popular'   most used recent swarm methods (GWO; HHO = most cited 2019-2024)
%            'cec'       CEC single-objective competition lineage (CMA-ES/IPOP, L-SHADE, jSO)
%            'own'       PSOCS (2022 paper) and the proposed L-SHADE-PSOCS
%   The proposed method MUST stay in the last row (statistics are computed against it).
%   To add L-SRTDE / RDE (CEC 2024 winners), wrap the authors' code in an opt_*.m with the same signature
%   (out = f(fun, lb, ub, opts)) and add a row here.
R = {
 'PSO',          @opt_pso,           'baseline', @(D) max(30, 3*D),             false;
 'CS',           @opt_cs,            'baseline', @(D) max(30, 3*D),             false;
 'GWO',          @opt_gwo,           'popular',  @(D) max(30, 3*D),             false;
 'HHO',          @opt_hho,           'popular',  @(D) max(30, 3*D),             false;
 'CMA-ES (IPOP)',@opt_cmaes,         'cec',      @(D) 4 + floor(3*log(D)),      true;
 'L-SHADE',      @opt_lshade,        'cec',      @(D) 18*D,                     false;
 'jSO',          @opt_jso,           'cec',      @(D) round(25*log(D)*sqrt(D)), true;
 'PSOCS',        @opt_psocs,         'own',      @(D) max(30, 3*D),             false;
 'LSHADE-PSOCS', @opt_lshade_psocs,  'own',      @(D) max(30, 3*D),             true};
end
