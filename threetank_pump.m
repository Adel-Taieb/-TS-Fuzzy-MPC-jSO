function Q = threetank_pump(V, P)
%THREETANK_PUMP  Pump flow [m^3/s] vs voltage (thesis Eq. 3.3, dead zone below 2.5 V).
V = V(:);
Vc = max(V, 2.5);
Q = zeros(size(V));
for i = 1:numel(P.pc), Q = Q + P.pc(i)*Vc.^(i-1); end
Q = max(Q, 0);
low = V < 2.5;
Q(low) = Q(low).*min(max((V(low) - P.Vdz)/(2.5 - P.Vdz), 0), 1);
Q = P.kp*Q;
end
