function A_otfs = build_otfs_matrix(K, L)
% 构造 OTFS 的 N x N 幺正变换矩阵 A_otfs
%
% 约定：
%   N = K*L
%   x 为 N x 1 向量，按列优先填入 delay-Doppler 网格 Xdd (K x L)
%   发射: s = A_otfs' * x
%   接收: y = A_otfs  * r
%
% 构造方式：
%   Xdd = reshape(x, K, L);
%   Xtf = Fk^H * Xdd * Fl;        (2D ISFFT)
%   s   = Xtf(:);                 (按列展开)

N = K * L;

Fk = dftmtx(K)/sqrt(K);   % K 点单位化 DFT
Fl = dftmtx(L)/sqrt(L);   % L 点单位化 DFT

A_otfs = zeros(N, N);

for col = 1:N
    % 单位脉冲输入
    x = zeros(N,1);
    x(col) = 1;

    % delay-Doppler 网格
    Xdd = reshape(x, K, L);           % 按列填充

    % 2D ISFFT：Fk^H 在行方向，Fl 在列方向
    Xtf = Fk' * Xdd * Fl;

    % 时域信号，按列展开
    s = Xtf(:);

    A_otfs(:, col) = s;
end

end
