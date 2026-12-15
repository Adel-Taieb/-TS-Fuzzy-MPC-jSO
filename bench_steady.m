function D = bench_steady(Vlist, Tsettle)
%BENCH_STEADY  Experiment E1: steady states for the static calibration (pump curve check + outlet coefficients).
%   Vlist : N x 2 voltage pairs [V1 V2] (default 12 pairs). Tsettle [s] hold time per pair (default 300).
%   Records h1,h2,h3 during the last 60 s of each plateau (mean and std) and the whole trace.
%   Then:  F = bench_fit_params(D);   -> cn1, cn2, mu13*sz, mu32*sz, cn3
C = bench_config();  P = threetank_params();
if nargin < 1 || isempty(Vlist)
    Vlist = [3.0 3.0; 4 4; 5 5; 6 6; 8 8; 5 3; 3 5; 6 3.5; 3.5 6; 7 4; 4 7; 4.5 4.5];
end
if nargin < 2, Tsettle = 300; end   % 300 s = 4 time constants; no draining between plateaus
io = bench_io(C, P);  N = size(Vlist,1);
D.Vlist = Vlist;  D.hss = zeros(N,3);  D.hstd = zeros(N,3);  D.trace = cell(N,1);
cleaner = onCleanup(@() io.close());
for n = 1:N
    H = zeros(Tsettle,3);  t0 = tic;
    for k = 1:Tsettle
        io.write(Vlist(n,:));  H(k,:) = io.read();
        if any(H(k,:) > C.hstop), io.write([0 0]); error('level above hstop'); end
        wait_until(t0, k*P.Ts);
    end
    D.trace{n} = H;  D.hss(n,:) = mean(H(end-59:end,:),1);  D.hstd(n,:) = std(H(end-59:end,:),0,1);
    fprintf('V=[%.1f %.1f] -> h=[%.3f %.3f %.3f] m\n', Vlist(n,:), D.hss(n,:));
end
io.write([0 0]);  bench_log('steady', D);
end
function wait_until(t0, tt), while toc(t0) < tt, pause(0.005); end, end
