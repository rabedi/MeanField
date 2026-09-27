function [s, A, B] = f0fi_2ndOrderTen_Dilute(p0, pi, mode, computeAB)
if (nargin < 4)
    computeAB = 1;
end
%1 -> bulk
%2 -> shear
% 0 is host
% i is inclusion
s = 0.5; % 2D
if (mode == 3)
    s = 1.0 / 3.0;
end
%if (computeAB == 0)
%    return;
%end
prat = pi / p0;
A = 1.0 / (1.0 + s * (prat - 1.0));
B = A * prat;
