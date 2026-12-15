function [y, u] = gen_ident_data(P, L, seed)
%GEN_IDENT_DATA  Open-loop excitation data (random-hold multilevel) for TS identification.
%   y : L x 2 measured levels [h1 h2] (with sensor noise),  u : L x 2 voltages.
%   Sample k: y(k) is measured, then u(k) is applied (-> y(k+1)).
if nargin >= 3, rng(seed); end
h = [0.1; 0.1; 0.1];
y = zeros(L,2);  u = zeros(L,2);
lo = 2.5;  hi = 8.0;                    % excitation range [V]
uc = lo + (hi-lo)*rand(1,2);  hold_left = [0 0];
for k = 1:L
    for j = 1:2
        if hold_left(j) <= 0
            uc(j) = lo + (hi-lo)*rand;
            hold_left(j) = randi([15 60]);
        end
        hold_left(j) = hold_left(j) - 1;
    end
    y(k,:) = h(1:2)' + P.sigma_meas*randn(1,2);
    u(k,:) = uc;
    h = threetank_step(h, uc', P, 0);
end
end
