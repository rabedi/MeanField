function [C6x6s, D6x6s, hos, pjos, Cs, As, fs] = MAIN_OneVolumeFraction(vfs, configName_woExt)
% vfs includes volume fraction of all phases [matrix, inclusion1, inclusion
%2, ...], e.g., [matrix, fiber, void]

isSiCB4C = 0;
is2Phase = 1;
cIB4C = 0.23905;

if nargin < 1
    % the last vf may or may not be included, if they don't add up to 1.
    % For example, [0.6, 0.3] below will turn to [0.6, 0.3, 0.1]
    % example: matrix, fiber, void (or matrix, inclusion1, inclusion2)
%    vfs = [0.6, 0.3, 0.1];
    vfs = [0.6, 0.3];
    if (is2Phase)
        vfs = [0.6, 0.4];
    end
    if (isSiCB4C)
        vfs = [1 - cIB4C, cIB4C];
    end
end

if nargin < 2
    configName_woExt = 'CC';
    configName_woExt = 'CC3Phase';
    if (is2Phase)
        configName_woExt = 'CC2Phase';
    else
        vfs = [0.45, 0.4, 0.15];
        configName_woExt = 'CC3PhaseNew';
    end
    %configName_woExt = 'CC_Real'
    if (isSiCB4C)
        configName_woExt = 'SiCB4C';
        configName_woExt = 'SiCB4CFake';
        configName_woExt = 'SiCB4CFakeTI';
    end
end
numAllPhases = length(vfs);
sumVFs = sum(vfs);
remainder = 1 - sumVFs;
if (remainder > 1e-4)
    numAllPhases = numAllPhases + 1;
    vfs(numAllPhases) = remainder;
end
omcI = vfs(1);
cI = 1 - omcI;
xis = ones(numAllPhases - 1, 1);
if ((numAllPhases > 2) && (omcI > 1e-3))
    for i = 2:numAllPhases
        xis(i - 1) = vfs(i) / cI;
    end
end

imf = IsoMeanField;
imf = imf.Read_IsoMeanField(configName_woExt);
imf.xis = xis;
    
b_compute_Diff = 1;
compute_sigma_versionToo = 1;
[hos, pjos, Cs, As, fs] = imf.Compute_1_Volumefraction(cI, b_compute_Diff, compute_sigma_versionToo);
n = length(hos);
for i = 1:n
    tmp = Cs(i, 1);
    if (~isnumeric(tmp) || (isnan(tmp)) || (tmp < 0))
        tmpnan = nan * ones(6, 6);
        C6x6s{i} = tmpnan;
        D6x6s{i} = tmpnan;
        continue;
    end
    C6x6 = zeros(6, 6);
    ho = hos{i};
    C11 = ho.K_mu_E_nu_lambdaC12_C11_K3D(6);
    C12 = ho.K_mu_E_nu_lambdaC12_C11_K3D(5);
    C33 = ho.muL_cLzn_czl_EL_nuL_dzmnuL(2);
    C13 = ho.muL_cLzn_czl_EL_nuL_dzmnuL(3);
    C44 = ho.muL_cLzn_czl_EL_nuL_dzmnuL(1);
    C66 = ho.K_mu_E_nu_lambdaC12_C11_K3D(2);
    C6x6(1, 1) = C11;
    C6x6(2, 2) = C11;
    C6x6(1, 2) = C12;
    C6x6(2, 1) = C12;
    C6x6(1, 3) = C13;
    C6x6(2, 3) = C13;
    C6x6(3, 1) = C13;
    C6x6(3, 2) = C13;
    C6x6(3, 3) = C33;
    C6x6(4, 4) = C44;
    C6x6(5, 5) = C44;
    C6x6(6, 6) = C66;
    D6x6 = inv(C6x6)
    ho.Dnormal
    C6x6s{i} = C6x6;
    D6x6s{i} = D6x6;
end

