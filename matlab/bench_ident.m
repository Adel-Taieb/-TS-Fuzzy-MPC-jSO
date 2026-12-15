function D = bench_ident(L, seed, name)
%BENCH_IDENT  Experiment E2: open-loop multilevel excitation (same law as gen_ident_data) -> [y,u] for ts_identify_offline.
%   Run twice: bench_ident(3000,11,'train') (50 min) and bench_ident(1500,12,'valid') (25 min).
%   Starts from the current level; the pumps are held at 2.5..8 V, levels change every 15..60 s.
if nargin < 1, L = 3000; end
if nargin < 2, seed = 11; end
if nargin < 3, name = 'ident'; end
C = bench_config();  P = threetank_params();  io = bench_io(C, P);  rng(seed);
cleaner = onCleanup(@() io.close());
lo = 2.5;  hi = 8.0;  y = zeros(L,3);  u = zeros(L,2);  hold_left = [0 0];  uc = lo + (hi-lo)*rand(1,2);
t0 = tic;
for k = 1:L
    for j = 1:2
        if hold_left(j) <= 0, uc(j) = lo + (hi-lo)*rand; hold_left(j) = randi([15 60]); end
        hold_left(j) = hold_left(j) - 1;
    end
    y(k,:) = io.read();  u(k,:) = uc;
    if any(y(k,:) > C.hstop), io.write([0 0]); error('level above hstop at k=%d', k); end
    io.write(uc);
    while toc(t0) < k*P.Ts, pause(0.005); end
    if mod(k,300) == 0, fprintf('k=%d/%d\n', k, L); end
end
io.write([0 0]);
D = struct('y', y, 'u', u, 'Ts', P.Ts, 'seed', seed);  bench_log(name, D);
end
