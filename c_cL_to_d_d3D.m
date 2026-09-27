function [d3D, d, d3DL] = c_cL_to_d_d3D(c, K, mode, cL, l, n)
% 3D
dim = 2;
if (mode == 3)
    dim = 3;
end
d = -c / K / dim;
if (mode ~= 21) % not plane strain
    d3D = d;
    d3DL = d3D;
end
if (mode == 22)
    d3DL = 0.0;
end
if (mode == 21)
	mat = -[dim * K, l; dim * l, n];
    cVec = [c; cL];
    d3D_vec = mat \ cVec;
    d3D = d3D_vec(1);
    d3DL = d3D_vec(2);
end
