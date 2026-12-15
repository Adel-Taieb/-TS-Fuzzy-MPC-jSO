function io = bench_io(C, P)
%BENCH_IO  Same interface for the real bench and for the simulator.
%   io.read()      -> [h1 h2 h3] levels [m] (median of C.nread readings)
%   io.write(V)    -> applies pump voltages [V1 V2] (clipped to [0 Vcc], 8-bit PWM quantisation)
%   io.close()
%   Real bench: MATLAB-ARDUINO toolbox of the thesis (server code with analogRead() replaced by the ultrasonic routine).
if nargin < 2, P = threetank_params(); end
switch C.mode
  case 'sim'
    st.h = [0.0; 0.0; 0.0]; st.V = [0 0];
    io.read  = @() simread();
    io.write = @(V) simwrite(V);
    io.close = @() [];
  case 'arduino'
    a = arduino(C.port);                                 % toolbox of the thesis
    io.read  = @() ardread(a, C);
    io.write = @(V) ardwrite(a, C, V);
    io.close = @() ardwrite(a, C, [0 0]);
  otherwise, error('bench_io: unknown mode');
end
    function h = simread()
        h = (st.h + P.sigma_meas*randn(3,1))';
    end
    function simwrite(V)
        V = round(min(max(V,0),C.Vcc)/C.Vcc*255)/255*C.Vcc;          % PWM quantisation
        st.h = threetank_step(st.h, V(:), P, 0);  st.V = V;
    end
end
function h = ardread(a, C)
H = zeros(C.nread, 3);
for i = 1:C.nread
    for j = 1:3
        d = a.analogRead(C.lvl_pins(j))*C.read_scale;
        if isempty(C.H_sensor), H(i,j) = d; else, H(i,j) = C.H_sensor - d; end
    end
end
h = median(H, 1);
end
function ardwrite(a, C, V)
V = min(max(V, 0), C.Vcc);
for j = 1:2, a.analogWrite(C.pwm_pins(j), round(255*V(j)/C.Vcc)); end
end
