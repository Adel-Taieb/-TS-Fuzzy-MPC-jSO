function s = levy_step(n, d, beta)
%LEVY_STEP  Mantegna's algorithm for Levy-stable steps (n x d).
sig = (gamma(1+beta)*sin(pi*beta/2) / (gamma((1+beta)/2)*beta*2^((beta-1)/2)))^(1/beta);
u = randn(n,d)*sig;  v = randn(n,d);
s = u ./ abs(v).^(1/beta);
end
