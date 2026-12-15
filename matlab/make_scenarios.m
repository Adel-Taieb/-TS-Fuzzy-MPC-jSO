function S = make_scenarios(Tend)
%MAKE_SCENARIOS  Reference / disturbance scenarios for the MIMO closed-loop tests.
%   S(s).name, .ref (Tend x 2 [m]), .leak(t) [m^2], .kpscale(t), .steps (list of [t ch r_old r_new])
t = (1:Tend)';
% S1: sequential steps on h1 then h2
r1 = 0.15 + 0.15*(t >= 50) - 0.05*(t >= 300);
r2 = 0.10 + 0.10*(t >= 150) + 0.05*(t >= 400);
S(1).name = 'S1: sequential steps';
S(1).ref = [r1 r2];  S(1).leak = @(k) 0;  S(1).kpscale = @(k) 1;
% S2: simultaneous opposite steps (coupling test)
r1 = 0.15 + 0.15*(t >= 50) - 0.10*(t >= 300);
r2 = 0.25 - 0.12*(t >= 50) + 0.15*(t >= 300);
S(2).name = 'S2: simultaneous steps';
S(2).ref = [r1 r2];  S(2).leak = @(k) 0;  S(2).kpscale = @(k) 1;
% S3: S1 + leak on T1 at t=250 and 15% pump-1/2 gain loss at t=400
S(3).name = 'S3: leak + pump drift';
S(3).ref = S(1).ref;
% leak 8e-6: holding h1 = 0.30 m then needs ~8.1 V (< 9 V). With 2e-5 it needs 11.3 V: infeasible
S(3).leak = @(k) 8e-6*(k >= 250);
S(3).kpscale = @(k) 1 - 0.15*(k >= 400);
for s = 1:numel(S)
    d = diff(S(s).ref, 1, 1);  idx = [];
    for ch = 1:2
        tt = find(abs(d(:,ch)) > 1e-9) + 1;
        for q = tt', idx = [idx; q ch S(s).ref(q-1,ch) S(s).ref(q,ch)]; end %#ok<AGROW>
    end
    S(s).steps = idx;
end
end
