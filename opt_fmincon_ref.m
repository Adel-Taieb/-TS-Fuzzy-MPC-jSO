function out = opt_fmincon_ref(fun, lb, ub, opts)
%OPT_FMINCON_REF  Local-NLP reference (SQP) on the same cost, warm-started; requires Optimization Toolbox.
%   The pump limits are imposed as LINEAR INEQUALITIES on the cumulative increments,
%       umin <= u(k-1) + sum_{i<=j} du_i <= umax   (needs opts.u_1, opts.umin, opts.umax, opts.m),
%   so that the clipping used by the population-based methods (repair) is never active inside the
%   feasible set.  Without this, a candidate with du > 0 at u = umax is clipped, the cost is flat in that
%   direction, the gradient is zero and SQP stops immediately: the controller then stays stuck at the
%   saturation (observed: V1 = 9 V forever with h1 far above its reference).
if nargin < 4, opts = struct(); end
D  = numel(lb);  x0 = zeros(1, D);
A = [];  b = [];
if all(isfield(opts, {'u_1','umin','umax','m'}))
    m = opts.m;  Nu = D/m;
    for ch = 1:m
        for j = 1:Nu
            row = zeros(1, D);  row((0:j-1)*m + ch) = 1;
            A = [A; row; -row];                                        %#ok<AGROW>
            b = [b; opts.umax(ch) - opts.u_1(ch); opts.u_1(ch) - opts.umin(ch)]; %#ok<AGROW>
        end
    end
end
if isfield(opts,'X0') && ~isempty(opts.X0)
    xw = opts.X0(1,:);
    if isempty(A) || all(A*xw' <= b + 1e-9), x0 = xw; end              % warm start only if feasible
end
if ~isempty(A) && any(A*x0' > b + 1e-9), x0 = zeros(1, D); end         % zero increments are feasible
cnt = 0;
f1  = @(x) counted(x);
op  = optimoptions('fmincon','Algorithm','sqp','Display','off','MaxFunctionEvaluations',2000);
[x, f] = fmincon(f1, x0, A, b, [], [], lb, ub, [], op);
out = struct('x', x, 'f', f, 'nfe', cnt, 'hist', f);
    function v = counted(x)
        cnt = cnt + 1;  v = fun(x);
    end
end
