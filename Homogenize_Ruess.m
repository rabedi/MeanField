function [pstar, As, Bs] = Homogenize_Ruess(ps, fs)
if nargin < 2
    ps = [1, 0.2, 0.4];
    fs = [0.7, 0.2, 0.1];
    fs = [0.7, 0.2]; % testing if it sums it to 1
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

Bs = ones(num_mat, 1);
pInvs = 1.0 ./ ps;
pInv_star = 0.0;
for i = 1:num_mat
    f = fs(i);
    pInv_star = pInv_star + f * pInvs(i);
end
pstar = 1.0 / pInv_star;

As = ones(num_mat, 1);
for i = 1:num_mat
    As(i) = pstar * (Bs(i) / ps(i));
end
