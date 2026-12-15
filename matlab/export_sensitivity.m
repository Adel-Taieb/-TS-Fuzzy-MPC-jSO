function export_sensitivity(SE, outdir)
%EXPORT_SENSITIVITY  paper/results/tab_sensitivity.tex : mean IAE, RMSI and Tc (median/p95) per configuration.
if nargin < 2, outdir = fullfile(fileparts(mfilename('fullpath')), '..', 'paper', 'results'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
ns = numel(SE.scen);
fid = fopen(fullfile(outdir,'tab_sensitivity.tex'),'w');
fprintf(fid, '\\begin{table}[t]\\centering\\small\n\\caption{Sensitivity (L-SHADE--PSOCS, warm start, %d noise seeds): IAE summed over both outputs [m\\,s], pump-increment RMSI [V], computation time median/95th percentile [ms]; defaults: $R=0.02$, $N_u=3$, $N_p=20$, NFE$=800$, $c=4$ (bold).}\n\\label{tab:sens}\n', SE.nRuns);
fprintf(fid, '\\begin{tabular}{l%s}\\toprule\nConfiguration', repmat('c', 1, 2*ns+1));
for s = 1:ns, fprintf(fid, ' & IAE %s & RMSI %s', strtok(SE.scen{s}, ':'), strtok(SE.scen{s}, ':')); end
fprintf(fid, ' & $T_c$ med/p95 \\\\ \\midrule\n');
def = {'R 0.02','Nu 3','Np 20','NFE 800','c 4'};
for k = 1:numel(SE.names)
    nm = strrep(SE.names{k}, '=', '$=$');
    isdef = any(strcmp(sprintf('%s %g', SE.group{k}, SE.value(k)), def));
    if k > 1 && ~strcmp(SE.group{k}, SE.group{k-1}), fprintf(fid, '\\midrule\n'); end
    if isdef, nm = ['\textbf{' nm '}']; end
    fprintf(fid, '%s', nm);
    for s = 1:ns
        fprintf(fid, ' & %.2f & %.2f', mean(SE.IAE(k,s,:)), mean(SE.RMSI(k,s,:)));
    end
    fprintf(fid, ' & %.0f / %.0f \\\\\n', 1e3*mean(reshape(SE.Tmed(k,:,:), [], 1)), 1e3*mean(reshape(SE.Tp95(k,:,:), [], 1)));
end
fprintf(fid, '\\bottomrule\\end{tabular}\\end{table}\n');  fclose(fid);
end
