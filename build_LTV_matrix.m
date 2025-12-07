function H = build_LTV_matrix(N, Lcp, h, l, fi)
% 构造去 CP 后的 N x N 时域 LTV 等效信道矩阵
%
% 对第 m 列：
%   输入为 delta_m，在 LTV 信道 + CP 下的输出（去 CP）就是 H(:,m)

H = zeros(N, N);

for m = 1:N
    x = zeros(N,1);
    x(m) = 1;                             % delta_m
    x_cp = [x(end-Lcp+1:end); x];         % 加 CP

    y_cp = ltv_channel(x_cp, h, l, fi);   % 通过 LTV 信道
    y    = y_cp(Lcp+1 : Lcp+N);           % 去 CP

    H(:,m) = y;
end
end
