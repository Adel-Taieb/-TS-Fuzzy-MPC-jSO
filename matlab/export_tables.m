function export_tables(B, RES, outdir)
%EXPORT_TABLES  Write LaTeX tables (booktabs) that paper/main.tex \input's if present:
%   tab_ranks.tex      mean ranks (+ Friedman p) and Wilcoxon-type counts vs. the proposed method, per dimension
%   tab_benchmark.tex  per-function mean error, one table per dimension (resized to the text width)
%   tab_mpc.tex        closed-loop indicators, one table per scenario
if nargin < 3, outdir = fullfile(fileparts(mfilename('fullpath')), '..', 'paper', 'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
if ~isempty(B)
    na = numel(B.algs);  nd = numel(B.dims);
    fid = fopen(fullfile(outdir,'tab_ranks.tex'),'w');
    fprintf(fid, '\\begin{table}[t]\\centering\\small\n');
    fprintf(fid, '\\caption{Mean rank over %d functions (lower is better), Friedman $p$-value, and number of functions where the proposed method is significantly better/equal/worse (rank-sum test, 5\\%%).}\n\\label{tab:ranks}\n', numel(B.ids));
    fprintf(fid, '\\begin{tabular}{ll%s}\\toprule\n', repmat('c', 1, 2*nd));
    fprintf(fid, 'Algorithm & Group');
    for d = 1:nd, fprintf(fid, ' & \\multicolumn{1}{c}{rank $D{=}%d$} & $+/{=}/{-}$ $D{=}%d$', B.dims(d), B.dims(d)); end
    fprintf(fid, ' \\\\ \\midrule\n');
    for a = 1:na
        fprintf(fid, '%s & %s', B.algs{a}, B.group{a});
        for d = 1:nd
            rk = sprintf('%.2f', B.rank{d}(a));
            if B.rank{d}(a) == min(B.rank{d}), rk = ['\textbf{' rk '}']; end
            if a < na
                w = B.wil{d}(a,:);  fprintf(fid, ' & %s & %d/%d/%d', rk, w(1), w(2), w(3));
            else
                fprintf(fid, ' & %s & --', rk);
            end
        end
        fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\midrule\nFriedman $p$ & ');
    for d = 1:nd, fprintf(fid, ' & %.1e & ', B.friedman_p(d)); end
    fprintf(fid, ' \\\\\n\\bottomrule\\end{tabular}\\end{table}\n');
    fclose(fid);

    fid = fopen(fullfile(outdir,'tab_benchmark.tex'),'w');
    for d = 1:nd
        fprintf(fid, '\\begin{table*}[t]\\centering\\scriptsize\n\\caption{Mean error $f-f^\\star$ over %d runs, $D=%d$, budget $%d\\,D$ evaluations (best per row in bold).}\n', B.nRuns, B.dims(d), B.nfeFactor);
        fprintf(fid, '\\label{tab:bench%d}\n\\resizebox{\\textwidth}{!}{\\begin{tabular}{l%s}\\toprule\nFunction', B.dims(d), repmat('c',1,na));
        fprintf(fid, ' & %s', B.algs{:});  fprintf(fid, ' \\\\ \\midrule\n');
        for q = 1:numel(B.ids)
            fprintf(fid, '%s', strrep(B.fname{q},'_','\_'));
            [~, best] = min(B.mean{d}(q,:));
            for a = 1:na
                s = sprintf('%.2e', B.mean{d}(q,a));
                if a == best, s = ['\textbf{' s '}']; end
                fprintf(fid, ' & %s', s);
            end
            fprintf(fid, ' \\\\\n');
        end
        fprintf(fid, '\\bottomrule\\end{tabular}}\\end{table*}\n\n');
    end
    fclose(fid);
end
if ~isempty(RES)
    fid = fopen(fullfile(outdir,'tab_mpc.tex'),'w');
    for s = 1:numel(RES.scen)
        fprintf(fid, '\\begin{table}[t]\\centering\\small\n\\caption{Closed-loop results, %s (mean over runs).}\n\\label{tab:mpc%d}\n', RES.scen{s}, s);
        fprintf(fid, '\\resizebox{\\columnwidth}{!}{\\begin{tabular}{lcccccc}\\toprule\nMethod & IAE$_1$ & IAE$_2$ & RMSI$_1$ & RMSI$_2$ & $T_c$ mean [ms] & $T_c$ max [ms] \\\\ \\midrule\n');
        for q = 1:numel(RES.names)
            m = RES.metrics{s,q};
            fprintf(fid, '%s & %.3f & %.3f & %.3f & %.3f & %.1f & %.1f \\\\\n', RES.names{q}, ...
                mean(arrayfun(@(x) x.IAE(1), m)), mean(arrayfun(@(x) x.IAE(2), m)), ...
                mean(arrayfun(@(x) x.RMSI(1), m)), mean(arrayfun(@(x) x.RMSI(2), m)), ...
                1e3*mean([m.Tc_mean]), 1e3*max([m.Tc_max]));
        end
        fprintf(fid, '\\bottomrule\\end{tabular}}\\end{table}\n\n');
    end
    fclose(fid);
end
end
