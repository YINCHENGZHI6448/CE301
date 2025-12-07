function Phi = build_dfn_matrix(N)
% 构造 N 点单位化 DFnT (离散菲涅尔变换) 矩阵，用于 OCDM
%
% 元素:
%   Phi(p+1, q+1) = 1/sqrt(N) * exp(-j*pi/N * (p - q)^2)
% p, q = 0,1,...,N-1
%
% Phi 是幺正矩阵: Phi * Phi' = I

p = (0:N-1).';     % 列向量
q = 0:N-1;         % 行向量

Phi = exp(-1j*pi/N * (p - q).^2) / sqrt(N);
end
