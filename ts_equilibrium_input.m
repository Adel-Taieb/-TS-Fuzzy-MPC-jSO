function [ur, A1, A2, B1, B2, cc] = ts_equilibrium_input(mdl, r)
%TS_EQUILIBRIUM_INPUT  Steady-state input [V] that holds output r (1x2, metres) in the current TS model.
z = r(:)';
W = ts_membership(z, mdl.V, mdl.A, mdl.eta);
T = zeros(size(mdl.Theta,1), 2);
for i = 1:mdl.c, T = T + W(i)*mdl.Theta(:,:,i); end
[A1,A2,B1,B2,cc] = theta_to_mats(T);
rn = z(:)/mdl.ys;
un = (B1 + B2) \ ((eye(2) - A1 - A2)*rn - cc);
ur = (un*mdl.us)';
end
