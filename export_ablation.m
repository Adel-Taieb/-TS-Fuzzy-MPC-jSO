function export_ablation(AB, outdir)
%EXPORT_ABLATION  paper/results/tab_ablation.tex : mean (std) IAE per variant and scenario, rank-sum p vs the full model.
if nargin < 2, outdir = fullfile(fileparts(mfilename('fullpath')), '..', 'paper', 'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
ns = numel(AB.scen);  nv = numel(AB.names);
fid = fopen(fullfile(outdir,'tab_ablation.tex'),'w');
fprintf(fid, '\\begin{table}[t]\\centering\\small\n\\caption{Ablation (solver L-SHADE--PSOCS warm, %d paired runs): IAE summed over both outputs [m\\,s], mean (std); $p$ = rank-sum test against the full model (n.s. if $p\\geq 0.05$). Last column: control activity (RMSI, V).}\n\\label{tab:ablation}\n', AB.nRuns);
fprintf(fid, '\\begin{tabular}{l%s}\\toprule\nVariant', repmat('c', 1, ns+1));
for s = 1:ns, fprintf(fid, ' & %s', strtok(AB.scen{s}, ':')); end
fprintf(fid, ' & RMSI (S%d) \\\\ \\midrule\n', ns);
for q = 1:nv
    fprintf(fid, '%s', AB.names{q});
    for s = 1:ns
        a = squeeze(AB.IAE(s,q,:));  t = sprintf('%.2f (%.2f)', mean(a), std(a));
        if q > 1
            p = mwu_p(a, squeeze(AB.IAE(s,1,:)));
            if p < 0.05, t = sprintf('%s, p=%.0e', t, p); else, t = [t ', n.s.']; end %#ok<AGROW>
        end
        fprintf(fid, ' & %s', t);
    end
    fprintf(fid, ' & %.2f \\\\\n', mean(squeeze(AB.RMSI(ns,q,:))));
end
fprintf(fid, '\\bottomrule\\end{tabular}\\end{table}\n');  fclose(fid);
if any(strcmp(AB.scen, 'S3: leak + pump drift')) || ns >= 3
    fprintf('\nIAE after the leak (k>=250), S3: ');  for q = 1:nv, fprintf(' %s=%.2f', AB.names{q}, mean(squeeze(AB.IAEd(ns,q,:)))); end, fprintf('\n');
end
end
