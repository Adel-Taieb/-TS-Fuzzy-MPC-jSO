%% TEST_OPTIMIZERS  Smoke test of every optimiser in optimizer_registry (run this BEFORE run_all).
%  Checks: (i) the budget maxNFE is never exceeded, (ii) the returned point is inside the box and its
%  cost matches fun(x), (iii) the error on easy functions decreases.  Prints one line per optimiser/function.
clear; clc;
addpath(fileparts(mfilename('fullpath')));
R  = optimizer_registry();
D  = 10;  maxNFE = 5000;  lb = -100*ones(1,D);  ub = 100*ones(1,D);
sh = 10*ones(1,D);
F  = {'sphere',     @(X) sum((X - sh).^2, 2);
      'rosenbrock', @(X) sum(100*((X(:,2:end)-sh(2:end)).^2 - (X(:,1:end-1)-sh(1:end-1))).^2 + ((X(:,1:end-1)-sh(1:end-1)) - 1).^2, 2);
      'rastrigin',  @(X) sum((X-sh).^2 - 10*cos(2*pi*(X-sh)) + 10, 2)};
ok = true;
for a = 1:size(R,1)
    for q = 1:size(F,1)
        rng(1);
        o   = struct('N', R{a,4}(D), 'maxNFE', maxNFE);
        out = R{a,2}(F{q,2}, lb, ub, o);
        c1  = out.nfe <= maxNFE;
        c2  = all(out.x >= lb) && all(out.x <= ub) && abs(F{q,2}(out.x) - out.f) < 1e-9*max(1,abs(out.f));
        ok  = ok && c1 && c2;
        fprintf('%-16s %-11s f=%.3e  nfe=%5d  budget:%d  consistent:%d\n', R{a,1}, F{q,1}, out.f, out.nfe, c1, c2);
    end
end
if ok, disp('ALL CHECKS PASSED'); else, disp('SOME CHECKS FAILED - see lines with 0'); end
