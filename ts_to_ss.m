function [Ai, Bi] = ts_to_ss(mdl)
%TS_TO_SS  Local state-space models (deviation coordinates, affine term dropped).
%   State x(k) = [y(k); y(k-1); u(k-1)] (6x1, normalised),  input u(k) (2x1, normalised):
%   x(k+1) = A_i x(k) + B_i u(k).
Ai = cell(1, mdl.c);  Bi = cell(1, mdl.c);
for i = 1:mdl.c
    [A1,A2,B1,B2] = theta_to_mats(mdl.Theta(:,:,i));
    Ai{i} = [A1 A2 B2; eye(2) zeros(2,4); zeros(2,6)];
    Bi{i} = [B1; zeros(2,2); eye(2)];
end
end
