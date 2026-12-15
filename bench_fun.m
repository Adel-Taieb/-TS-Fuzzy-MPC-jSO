function [f, fstar, name] = bench_fun(id, D)
%BENCH_FUN  Vectorised test function (X: N x D -> N x 1).
%   If the official CEC-2017 mex 'cec17_func' is on the path, ids 1..30 call it (fstar = 100*id).
%   Otherwise 8 self-contained shifted/rotated functions are used (ids 101..108) so that the pipeline
%   runs out of the box; for the paper use CEC-2017 (or CEC-2022) and report that suite.
if id <= 30 && exist('cec17_func','file') == 3
    f = @(X) cec17_func(X', id)';  fstar = 100*id;  name = sprintf('CEC17-F%d', id);  return;
end
rs = RandStream('mt19937ar','Seed',id*1000 + D);
sh = (rs.rand(1,D) - 0.5)*100*0.8;                  % shift
[Q,~] = qr(rs.randn(D));                            % rotation
rot = @(X) (X - sh)*Q;
switch id
    case 101, name = 'Rot. high-cond. elliptic';  f = @(X) sum((1e6.^((0:D-1)/(D-1))).*rot(X).^2, 2);
    case 102, name = 'Rot. Rosenbrock';           f = @(X) rosen(rot(X)*0.02 + 1);
    case 103, name = 'Rot. Rastrigin';            f = @(X) rast(rot(X)*0.0512);
    case 104, name = 'Rot. Ackley';               f = @(X) ackl(rot(X)*0.5);
    case 105, name = 'Rot. Griewank';             f = @(X) grie(rot(X)*6);
    case 106, name = 'Rot. Schwefel 1.2';         f = @(X) schw12(rot(X));
    case 107, name = 'Rot. Levy';                 f = @(X) levyf(rot(X)*0.1);
    case 108, name = 'Rot. Weierstrass-like';     f = @(X) weier(rot(X)*0.005);
    otherwise, error('unknown id');
end
fstar = 0;
end
function v = rosen(Z),  v = sum(100*(Z(:,1:end-1).^2 - Z(:,2:end)).^2 + (Z(:,1:end-1) - 1).^2, 2); end
function v = rast(Z),   v = sum(Z.^2 - 10*cos(2*pi*Z) + 10, 2); end
function v = ackl(Z),   D = size(Z,2); v = -20*exp(-0.2*sqrt(sum(Z.^2,2)/D)) - exp(sum(cos(2*pi*Z),2)/D) + 20 + exp(1); end
function v = grie(Z),   D = size(Z,2); v = sum(Z.^2,2)/4000 - prod(cos(Z./sqrt(1:D)),2) + 1; end
function v = schw12(Z), v = sum(cumsum(Z,2).^2, 2); end
function v = levyf(Z),  w = 1 + (Z-1)/4; v = sin(pi*w(:,1)).^2 + sum((w(:,1:end-1)-1).^2.*(1+10*sin(pi*w(:,1:end-1)+1).^2),2) + (w(:,end)-1).^2.*(1+sin(2*pi*w(:,end)).^2); end
function v = weier(Z)
a = 0.5; b = 3; kmax = 20; D = size(Z,2); v = zeros(size(Z,1),1);
for k = 0:kmax, v = v + sum(a^k*cos(2*pi*b^k*(Z + 0.5)), 2); end
v = v - D*sum(a.^(0:kmax).*cos(pi*b.^(0:kmax)));
end
