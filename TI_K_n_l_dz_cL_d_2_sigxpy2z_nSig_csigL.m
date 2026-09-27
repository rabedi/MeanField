function [sigxpy2z, nSig, csigL] = TI_K_n_l_dz_cL_d_2_sigxpy2z_nSig_csigL(K, n, l, dz, hasThermal, cL, d)
% K: transverse bulk
% n: C33
% l: C13
% d & dz:           transverse plane    eps = D sig + dz epsz + d delT
% cL (& n = czL):   longitudinal plane  sig = C eps + n epsz  + cL delT
% 
% output:
% sigz = sigih2z * (sig_x + sig_y)/2 + nSig * epsz + csigL * delT

dim = 2;
sigxpy2z = 0.5 * l / K; % nuL
nSig = n + dim * l * dz; % EL
csigL = 0.0;
if (hasThermal)
    csigL = cL + dim * l * d;  % -EL d3DL
end