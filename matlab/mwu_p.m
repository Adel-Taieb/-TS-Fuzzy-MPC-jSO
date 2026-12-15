function p = mwu_p(a, b)
%MWU_P  Two-sided Mann-Whitney U / Wilcoxon rank-sum p-value (normal approximation with tie and
%   continuity corrections).  Base MATLAB only (no Statistics Toolbox).  Valid for >= 10 runs per sample.
a = a(:);  b = b(:);  n1 = numel(a);  n2 = numel(b);  n = n1 + n2;
x = [a; b];  [xs, ix] = sort(x);
rk = (1:n)';  i = 1;
while i <= n
    j = i;
    while j < n && xs(j+1) == xs(i), j = j + 1; end
    rk(i:j) = mean(i:j);  i = j + 1;
end
ranks = zeros(n,1);  ranks(ix) = rk;
U1 = sum(ranks(1:n1)) - n1*(n1 + 1)/2;
[~, ~, ic] = unique(xs);  t = accumarray(ic, 1);
sg = sqrt(n1*n2/12*((n + 1) - sum(t.^3 - t)/(n*(n - 1))));
if sg == 0, p = 1; return; end
z = max((abs(U1 - n1*n2/2) - 0.5)/sg, 0);
p = erfc(z/sqrt(2));
end
