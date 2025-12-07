function r = ltv_channel(s_cp, h, l, fi)
% Doubly-selective (时变) 信道
% r[n] = sum_i h_i * exp(-j2π f_i n) * s[n - l_i]
%
% 输入:
%   s_cp : (N+Lcp) x 1, 带 CP 的发送信号
%   h(i) : 第 i 条径的复增益
%   l(i) : 第 i 条径离散时延 (整数采样)
%   fi(i): 第 i 条径归一化 Doppler (cycle per sample)

L = length(s_cp);
P = length(h);
n = (0:L-1).';

r = zeros(L,1);

for i = 1:P
    idx  = n - l(i);                 % 对应发送采样索引
    mask = (idx >= 0) & (idx < L);   % 有效范围
    n_eff = n(mask);
    r(mask) = r(mask) + ...
        h(i) .* exp(-1j*2*pi*fi(i)*n_eff) .* s_cp(idx(mask)+1);
end
end
