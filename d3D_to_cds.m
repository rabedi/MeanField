function [c, cL, d] = d3D_to_cds(d3D, K, mode, d3DL, l, n)
% 3D
dim = 2;
if (mode == 3)
    dim = 3;
end
if (mode ~= 21) % not plane strain
    d = d3D;
    c = -dim * K * d3D;
    cL = c;
end
if (mode == 22)
    cL = 0.0;
end
if (mode == 21)
    c  = -(dim * K * d3D + l * d3DL);
    cL = -(dim * l * d3D + n * d3DL);
    d = -c / K / dim;
end
