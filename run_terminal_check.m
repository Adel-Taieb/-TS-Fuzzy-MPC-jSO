% RUN_TERMINAL_CHECK  Lance lmi_terminal_design sur le modele identifie (results.mat) et affiche les resultats
% a comparer avec verify/verify_output.txt (logdet X attendu ~ -11.82, trace P ~ 76, Omega ~ [138 369] mm).
% Prerequis : YALMIP + un solveur SDP (SeDuMi, SDPT3, MOSEK ou SCS) dans le path, et results.mat dans le dossier courant.
clear; clc;
if exist('sdpvar','file') ~= 2
    error('YALMIP introuvable : installez YALMIP (yalmip.github.io) et un solveur SDP, puis addpath(genpath(...)).');
end
S   = load('results.mat');                 % doit contenir la structure mdl (modele TS identifie)
mdl = S.mdl;
Qn  = [1 1];  Rn = [0.02 0.02];
udev_n  = [2.3 1.8]/mdl.us;                % marges (V) jusqu'aux limites pompe [2.5, 9] V, normalisees
dudev_n = [1 1]/mdl.us;                    % |du| <= 1 V, normalise
term = lmi_terminal_design(mdl, Qn, Rn, udev_n, dudev_n);
X = inv(term.P);
fprintf('logdet X = %.3f (attendu -11.82)\n', log(det(X)));
fprintf('trace P  = %.1f (attendu 76.4)\n', trace(term.P));
fprintf('Omega : ecart max de sortie [mm] = %.1f  %.1f (attendu 137.9  368.6)\n', ...
        1000*mdl.ys*sqrt(X(1,1)), 1000*mdl.ys*sqrt(X(2,2)));
[Ai,Bi] = ts_to_ss(mdl);
for i = 1:numel(Ai), fprintf('rayon spectral sommet %d : %.3f\n', i, max(abs(eig(Ai{i}+Bi{i}*term.L)))); end
save terminal_design.mat term
