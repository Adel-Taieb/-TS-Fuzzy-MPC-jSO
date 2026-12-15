function h = threetank_step(h, u, P, leak)
%THREETANK_STEP  Integrate the nonlinear 3-tank plant over one sampling period (RK4).
%   h    : [h1;h2;h3] levels [m] (column)
%   u    : [V1;V2] pump voltages [V]
%   leak : leak orifice section on T1 [m^2] (optional, default 0)
if nargin < 4, leak = 0; end
h = h(:);  u = u(:);
nsub = 10;  dt = P.Ts/nsub;
Qin = threetank_pump(u, P);
for s = 1:nsub
    k1 = rhs(h,           Qin, P, leak);
    k2 = rhs(h+0.5*dt*k1, Qin, P, leak);
    k3 = rhs(h+0.5*dt*k2, Qin, P, leak);
    k4 = rhs(h+dt*k3,     Qin, P, leak);
    h  = max(h + dt/6*(k1 + 2*k2 + 2*k3 + k4), 0);
end
end

function dh = rhs(x, Qin, P, leak)
x   = max(x, 0);
q13 = P.mu13*P.sz*sign(x(1)-x(3))*sqrt(2*P.g*abs(x(1)-x(3)));
q32 = P.mu32*P.sz*sign(x(3)-x(2))*sqrt(2*P.g*abs(x(3)-x(2)));
q10 = P.cn1*sqrt(2*P.g*x(1));
q20 = P.cn2*sqrt(2*P.g*x(2));
q30 = P.cn3*sqrt(2*P.g*x(3));
ql  = leak*sqrt(2*P.g*x(1));
dh  = [(Qin(1) - q13 - q10 - ql)/P.A;
       (Qin(2) + q32 - q20)/P.A;
       (q13 - q32 - q30)/P.A];
end
