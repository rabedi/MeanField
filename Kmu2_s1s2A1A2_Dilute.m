function [s1, s2, A1, A2, B1, B2] = Kmu2_s1s2A1A2_Dilute(K0, mu0, Ki, mui, mode, computeB)
%1 -> bulk
%2 -> shear
% 0 is host
% i is inclusion
[s1, s2] = Kmu2_s1s2(K0, mu0, mode);
Krat = Ki / K0;
A1 = 1.0 / (1.0 + s1 * (Krat - 1.0));
murat = mui / mu0;
A2 = 1.0 / (1.0 + s2 * (murat - 1.0));
%B1 = 0.0;
%B2 = 0.0;

%if (computeB)
    B1 = A1 * Krat;
    B2 = A2 * murat;
%end
