function C = bench_config()
%BENCH_CONFIG  Hardware settings of the real three-tank bench. EDIT the [EDIT] lines once.
C.mode      = 'sim';          % 'sim' = dry run on the simulator (test the whole chain first), 'arduino' = real bench
C.port      = 'COM3';         % [EDIT] Arduino serial port
C.pwm_pins  = [5 6];          % [EDIT] PWM pins driving TIP121 of pump P1 and pump P2
C.lvl_pins  = [1 2 3];        % [EDIT] "analogRead" channels of the modified server code: sensors of T1, T2, T3
C.read_scale = 1e-2;          % [EDIT] conversion of what analogRead returns to metres (1e-2 if it returns cm)
C.H_sensor  = 0.58;           % [EDIT] distance sensor -> tank bottom [m]. h = H_sensor - distance. Set [] if analogRead already returns the level
C.nread     = 3;              % successive readings per sample, median taken (rejects ultrasonic outliers)
C.hstop     = 0.50;           % emergency level [m]: both pumps are switched off above it
C.Vcc       = 9;              % pump supply [V]
end
