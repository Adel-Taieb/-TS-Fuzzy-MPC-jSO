function plot_closed_loop(RES, s, outdir, sel)
%PLOT_CLOSED_LOOP  Tracking, inputs and Tc figures for scenario s (saved as PDF in paper/figs).
%   sel (optional) : indices of the methods to draw (default all), e.g. sel = [1 2 7 9] to keep the figure readable.
%   Methods 1-7 use solid lines of 7 distinct colours, methods 8+ reuse the colours with dashed lines.
%   The legend is drawn in the empty 6th panel (dummy lines), so it is never empty.
if nargin < 3 || isempty(outdir), outdir = fullfile(fileparts(mfilename('fullpath')), '..', 'paper', 'figs'); end
if ~exist(outdir,'dir'), mkdir(outdir); end
nm = RES.names;  if nargin < 4 || isempty(sel), sel = 1:numel(nm); end
c7 = lines(7);
f = figure('Position',[100 100 950 720]);
for ch = 1:2
    subplot(3,2,ch); hold on; grid on;
    for q = sel, plot(RES.traj{s,q}.Y(:,ch), 'Color', c7(mod(q-1,7)+1,:), 'LineStyle', ls(q)); end
    plot(RES.traj{s,sel(1)}.ref(:,ch), 'k--', 'LineWidth', 1.2); ylabel(sprintf('h_%d [m]', ch));
    subplot(3,2,2+ch); hold on; grid on;
    for q = sel, plot(RES.traj{s,q}.U(:,ch), 'Color', c7(mod(q-1,7)+1,:), 'LineStyle', ls(q)); end
    ylabel(sprintf('V_%d [V]', ch));
end
subplot(3,2,5); hold on; grid on;
for q = sel, plot(1e3*RES.traj{s,q}.Tc, 'Color', c7(mod(q-1,7)+1,:), 'LineStyle', ls(q)); end
Ts_ms = 1e3;  yline(0.5*Ts_ms, 'k:', '0.5 T_s');
ylabel('T_c [ms]'); xlabel('t [s]'); ylim([0 1000]);   % first-call / OS spikes (>1 s) are clipped; report median and p95 in the text
subplot(3,2,6); hold on; axis off;
for q = sel, plot(nan, nan, 'Color', c7(mod(q-1,7)+1,:), 'LineStyle', ls(q), 'LineWidth', 1.5, 'DisplayName', nm{q}); end
plot(nan, nan, 'k--', 'DisplayName', 'reference');
legend('Location', 'west', 'Box', 'off');
exportgraphics(f, fullfile(outdir, sprintf('closed_loop_S%d.pdf', s)));
end

function st = ls(q)
if q <= 7, st = '-'; else, st = '--'; end
end
