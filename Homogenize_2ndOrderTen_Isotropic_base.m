function [pstar, As, Bs] = Homogenize_2ndOrderTen_Isotropic_base(ps, fs, mode, doCorrection, p0, computeB)
%2ndOrder Tensor refers to a 2nd order property such anti-plane stiffness,
%heat conduction, some of EM properties

% p0 < 0 (default: MT and DD): doCorrection = 1 -> MT, = 0 -> DD
% p0 can be other values (HS+, HS-, Voigt, Reuss)
% SC loops this

% mode 3: 3D
% mode 21: plane strain
% mode 22: plane stress
if nargin < 2
    ps = [1, 0.2, 0.4];
    fs = [0.7, 0.2, 0.1];
    fs = [0.7, 0.2]; % testing if it sums it to 1
end
if nargin < 3
    mode = 21;
end
if nargin < 4
    doCorrection = 1;
end
if nargin < 5
    p0 = -1;
end
if nargin < 6
    computeB = 1;
end
if (~doCorrection)
    computeB = 1.0;
end

num_mat = length(ps);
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

As = zeros(num_mat, 1);
Bs = zeros(num_mat, 1);
st = 1;
if (p0 < 0)
    p0 = ps(1);
    st = 2;
end

sumfsAs = 0.0;
if (st == 2)
    As(1) = 1;
    sumfsAs = fs(1) * As(1);
end
for i = st:num_mat
    f = fs(i);
    [s, As(i), Bs(i)] = f0fi_2ndOrderTen_Dilute(p0, ps(i), mode);
    sumfsAs = sumfsAs + f * As(i);
end
% correction
if (doCorrection)
    As = As / sumfsAs;
    pstar = 0.0;
    for i = 1:num_mat
        f = fs(i);
        pstar = pstar + f * As(i) * ps(i);
    end

    if (computeB)
        for i = 1:num_mat
            Bs(i) = As(i) * ps(i) / pstar;
        end
    end
else
    pM = ps(1);
    pstar = pM;
    for i = 1:num_mat
        f = fs(i);
        pstar = pstar + f * As(i) * (ps(i) - pM);
    end
end

%sumAs = sum(As .* fs')
%sumBs = sum(Bs .* fs')
