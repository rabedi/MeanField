function [Kstar, mustar, AKs, Amus, BKs, Bmus] = Homogenize_Kmu_Isotropic_base(Ks, mus, fs, mode, doCorrection, K0, mu0, computeB)
% K0, mu0 < 0 (default: MT and DD): doCorrection = 1 -> MT, = 0 -> DD
% K0, mu0 can be other values (HS+, HS-, Voigt, Reuss)
% SC loops this

% mode 3: 3D
% mode 21: plane strain
% mode 22: plane stress
if nargin < 3
    Ks = [1, 0.2, 0.4];
    mus = [1, 0.4, 1.2];
    fs = [0.7, 0.2, 0.1];
    fs = [0.7, 0.2]; % testing if it sums it to 1
end
if nargin < 4
    mode = 21;
end
if nargin < 5
    doCorrection = 1;
end
if nargin < 6
    K0 = -1;
end
if nargin < 7
    mu0 = -1;
end
if nargin < 8
    computeB = 1;
end
if (~doCorrection)
    computeB = 1.0;
end

num_mat = length(Ks);
num_fs = length(fs);
if (num_fs < num_mat)
    sm = sum(fs);
    vl = (1 - sm) / (num_mat - num_fs);
    for j = num_fs + 1:num_mat
        fs(j) = vl;
    end
else
    fs = fs / sum(fs);
end

AKs = zeros(num_mat, 1);
Amus = zeros(num_mat, 1);
BKs = zeros(num_mat, 1);
Bmus = zeros(num_mat, 1);
st = 1;
if (K0 < 0)
    K0 = Ks(1);
    st = 2;
end
if (mu0 < 0)
    mu0 = mus(1);
    st = 2;
end
sumfsAKs = 0.0;
sumfsAmus = 0.0;
if (st == 2)
    AKs(1) = 1;
    Amus(1) = 1;
    sumfsAKs = fs(1) * AKs(1);
    sumfsAmus = fs(1) * Amus(1);
end
for i = st:num_mat
    f = fs(i);
    [s1, s2, AKs(i), Amus(i), BKs(i), Bmus(i)] = Kmu2_s1s2A1A2_Dilute(K0, mu0, Ks(i), mus(i), mode, computeB);
    sumfsAKs = sumfsAKs + f * AKs(i);
    sumfsAmus = sumfsAmus + f * Amus(i);
end
% correction
if (doCorrection)
    AKs = AKs / sumfsAKs;
    Amus = Amus / sumfsAmus;

    Kstar = 0.0;
    mustar = 0.0;
    for i = 1:num_mat
        f = fs(i);
        Kstar = Kstar + f * AKs(i) * Ks(i);
        mustar = mustar + f * Amus(i) * mus(i);
    end

    if (computeB)
        for i = 1:num_mat
            BKs(i) = AKs(i) * Ks(i) / Kstar;
            Bmus(i) = Amus(i) * mus(i) / mustar;
        end
    end
else
    KM = Ks(1);
    muM = mus(1);
    Kstar = KM;
     mustar = muM;
    for i = 2:num_mat
        f = fs(i);
        Kstar = Kstar + f * AKs(i) * (Ks(i) - KM);
        mustar = mustar + f * Amus(i) * (mus(i) - muM);
    end
end

%sumAKs = sum(AKs .* fs')
%sumAmus = sum(Amus .* fs')
%sumBKs = sum(BKs .* fs')
%sumBmus = sum(Bmus .* fs')
