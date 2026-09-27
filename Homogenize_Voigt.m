function [pstar, As, Bs] = Homogenize_Voigt(ps, fs, computeB)
if nargin < 2
    ps = [1, 0.2, 0.4];
    fs = [0.7, 0.2, 0.1];
    fs = [0.7, 0.2]; % testing if it sums it to 1
end
if nargin < 3
    computeB = 1;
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

As = ones(num_mat, 1);
pstar = 0;
for i = 1:num_mat
    f = fs(i);
    pstar = pstar + f * ps(i);
end

if (~computeB)
    Bs = [];
    return;
end
for i = 1:num_mat
    Bs(i) = ps(i) / pstar;
end
