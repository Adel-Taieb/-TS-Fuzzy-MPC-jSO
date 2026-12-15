function X = init_pop(lb, ub, N, X0)
%INIT_POP  Random population in [lb,ub]; rows of X0 (warm start) replace the first individuals.
D = numel(lb);
X = lb + rand(N,D).*(ub - lb);
if nargin > 3 && ~isempty(X0)
    k = min(size(X0,1), N);
    X(1:k,:) = min(max(X0(1:k,:), lb), ub);
end
end
