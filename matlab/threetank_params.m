function P = threetank_params()
%THREETANK_PARAMS  Coupled three-tank bench (2 DC pumps, 2 ultrasonic level outputs).
%
%   Source of the values: H. Salhi, PhD thesis, Ch. 3 (Table 3.1, Fig. 3.7, Fig. 3.8, Table 3.3).
%   Topology: T1 --(Q13)--> T3 --(Q32)--> T2 (tanks in series), pump P1 -> T1, P2 -> T2.
%   Items marked [FIT] / [ASSUMED] are NOT in the thesis and must be confirmed on the bench
%   with bench_calib.m (see the experimental protocol).

P.g    = 9.81;
P.A    = 0.0144;      % tank section, 0.12 x 0.12 m   (Table 3.1)
P.Hmax = 0.55;        % tank height [m]               (Table 3.1)
P.sz   = 2e-5;        % connecting pipe section [m^2]  (Table 3.1, "Sn")
P.mu13 = 0.5;  P.mu32 = 0.5;   % [ASSUMED] discharge coefficients of the T1-T3-T2 links
% Lumped outlet coefficient c = mu*s_outlet [m^2], Q_out = c*sqrt(2 g h).
% [FIT] from the thesis steady states (V1=3.5,5,6,8 V -> h1=0.24,0.30,0.38,0.44 m): c = 4.3e-5 ... 5.7e-5.
P.cn1  = 5.0e-5;  P.cn2 = 5.0e-5;      % T1, T2 outlets (identical tanks) [m^2]
P.cn3  = 0;                            % T3 outlet (PT3): 0 = closed. Set it if PT3 is open on your bench.
% Pump curve, thesis Eq. (3.3): Q = sum_{i=0..7} p_i V^i  [m^3/s], measured on 2.5..9 V
P.pc   = [-1.4632e-8 -0.0010393 0.0011599 -0.0005116 0.00011723 -1.4752e-5 9.6777e-7 -2.5887e-8];
P.Vdz  = 2.3;         % [ASSUMED] pump dead zone: Q = 0 below 2.3 V, linear ramp up to 2.5 V
P.kp   = 1;           % multiplicative pump-gain factor (1 = nominal; used by the gain-loss scenario)
P.Vmin = 0;  P.Vmax = 9;       % Vcc = 9 V, 8-bit PWM (resolution 9/255 V)
P.dVmax = 1;                   % max voltage increment per sample [V]
P.hmax = 0.50;                 % software safety level [m] (tank height 0.55 m)
P.Ts   = 1;                    % sampling period [s]
P.sigma_meas = 3e-3;           % [ASSUMED] HY-SRF05 noise std [m], read from the noise band of Fig. 3.8
end
