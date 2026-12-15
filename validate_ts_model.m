function r = validate_ts_model(mdl, y, u, Np)
%VALIDATE_TS_MODEL  Open-loop multi-step prediction RMSE [m] per horizon and per output.
%   Returns r : Np x 2.  Use fresh data (not used for identification).
L  = size(y,1);  st = 3:10:(L-Np);
rm = zeros(numel(st), Np, 2);
for s = 1:numel(st)
    k  = st(s);
    Up = permute(u(k:k+Np-1,:), [3 2 1]);                 % 1 x 2 x Np
    Yp = ts_predict_batch(mdl, y(k,:), y(k-1,:), u(k-1,:), Up, Np, Np, []);
    tr = permute(y(k+1:k+Np,:), [3 2 1]);
    rm(s,:,:) = permute((Yp - tr).^2, [1 3 2]);
end
r = sqrt(squeeze(mean(rm,1)));                            % Np x 2
end
