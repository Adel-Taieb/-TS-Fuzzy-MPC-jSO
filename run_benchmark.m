function B = run_benchmark(dims, nRuns, nfeFactor, ids)
%RUN_BENCHMARK  Benchmark of all optimisers of optimizer_registry() with rank-based statistics.
%   dims (default [10 30]), nRuns (default 15; CEC protocol: 25-51), nfeFactor (default 1000; CEC: 10000),
%   ids (default 101:108 = built-in rotated functions; use 1:30 without 2 when cec17_func.mex is on the path).
%   Per function and dimension: mean/std of the error f - f* over runs (errors < 1e-8 set to 0, CEC rule).
%   Statistics: mean rank over functions + Friedman test (base MATLAB), and Mann-Whitney U (Wilcoxon rank-sum)
%   of every algorithm against the proposed one (last registry row) at the 5 % level -> [proposed better, tie, worse].
if nargin < 1, dims = [10 30]; end
if nargin < 2, nRuns = 15;     end
if nargin < 3, nfeFactor = 1000; end
if nargin < 4, ids = 101:108;  end
R  = optimizer_registry();  na = size(R,1);
B.algs = R(:,1)';  B.group = R(:,3)';  B.ids = ids;  B.dims = dims;  B.nRuns = nRuns;  B.nfeFactor = nfeFactor;
for d = 1:numel(dims)
    D = dims(d);
    for q = 1:numel(ids)
        [f, fs, nm] = bench_fun(ids(q), D);  B.fname{q} = nm;
        for a = 1:na
            e = zeros(nRuns,1);
            for r = 1:nRuns
                rng(7000 + r);
                o = struct('N', R{a,4}(D), 'maxNFE', nfeFactor*D);
                out = R{a,2}(f, -100*ones(1,D), 100*ones(1,D), o);
                e(r) = max(out.f - fs, 0);  if e(r) < 1e-8, e(r) = 0; end
            end
            B.err{d}{q,a} = e;
            B.mean{d}(q,a) = mean(e);  B.std{d}(q,a) = std(e);
        end
        fprintf('D=%d  %-26s  %s\n', D, nm, sprintf('%.2e ', B.mean{d}(q,:)));
    end
    B.rank{d}  = mean_ranks(B.mean{d});
    k = na;  nf = numel(ids);
    chi2 = 12*nf/(k*(k+1))*(sum(B.rank{d}.^2) - k*(k+1)^2/4);
    B.friedman_chi2(d) = chi2;
    B.friedman_p(d)    = gammainc(chi2/2, (k-1)/2, 'upper');
    B.wil{d} = zeros(na-1, 3);
    for a = 1:na-1
        for q = 1:nf
            p = mwu_p(B.err{d}{q,end}, B.err{d}{q,a});
            if p >= 0.05, B.wil{d}(a,2) = B.wil{d}(a,2) + 1;
            elseif B.mean{d}(q,end) < B.mean{d}(q,a), B.wil{d}(a,1) = B.wil{d}(a,1) + 1;
            else, B.wil{d}(a,3) = B.wil{d}(a,3) + 1;
            end
        end
    end
end
end

function r = mean_ranks(M)
[nf, na] = size(M);  Rk = zeros(nf, na);
for i = 1:nf
    [s, ix] = sort(M(i,:));  rk = 1:na;
    for v = unique(s), k = (s == v); rk(k) = mean(find(k)); end   % average ranks for ties
    Rk(i, ix) = rk;
end
r = mean(Rk, 1);
end
