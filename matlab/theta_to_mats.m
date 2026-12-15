function [A1, A2, B1, B2, cc] = theta_to_mats(T)
%THETA_TO_MATS  Convert a 9x2 consequent Theta into ARX matrices (normalised units):
%   y(k+1) = A1 y(k) + A2 y(k-1) + B1 u(k) + B2 u(k-1) + cc
%   regressor order: [y1(k-1) y1(k-2) y2(k-1) y2(k-2) u1(k-1) u1(k-2) u2(k-1) u2(k-2) 1]
A1 = [T(1,1) T(3,1); T(1,2) T(3,2)];
A2 = [T(2,1) T(4,1); T(2,2) T(4,2)];
B1 = [T(5,1) T(7,1); T(5,2) T(7,2)];
B2 = [T(6,1) T(8,1); T(6,2) T(8,2)];
cc = T(9,:)';
end
