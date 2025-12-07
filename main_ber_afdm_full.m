% main_ber_afdm_full.m
% LTV 信道下 OFDM / AFDM / OCDM / OTFS 的 BER-SNR 瀑布曲线
% 已集成：
% 1) AFDM 非零 c1（拉开和 OFDM 的差距）
% 2) 高 SNR 段使用更多帧数，减小统计抖动
% 3) 画图前对 BER 做轻微平滑，让瀑布更顺滑

clear; clc; close all;

%% ================= 基本参数 =================
N   = 64;          % 每帧符号数
M   = 4;           % QPSK
Nb  = log2(M);     % 每个符号 bit 数
Lcp = 2;           % CP 长度 (>= 最大时延 tap，这里 l_max=2)
P   = 3;           % 多径数

% LTV 信道多普勒上限 (归一化到子载波间隔)
alpha_max = 2;     % 想让信道更温柔可以改成 1.0

% OTFS 网格
K = 8; L = 8;      % K*L 必须等于 N

% SNR 扫描范围（为了瀑布更明显，拉到 30 dB）
SNRdB  = 0:3:30;
N_SNR  = numel(SNRdB);

% 每个 SNR 点的帧数设定
Nframe_base = 3000;   % 低 SNR 段帧数
Nframe_hi   = 10000;  % 高 SNR 段帧数（例如 SNR>=18 dB）

fprintf('Nframe_base = %d, Nframe_hi = %d\n', Nframe_base, Nframe_hi);

%% ================= 构造各波形的幺正矩阵 A =================
% 统一约定：
%   发射： s = A' * x
%   接收： y = A  * r
%   等效信道： H_eff = A * H * A'

n = (0:N-1).';
F = dftmtx(N)/sqrt(N);   % N 点单位化 DFT

% ---------- 1) OFDM ----------
A_ofdm = F;

% ---------- 2) AFDM ----------
% guard 参数
xi = 1;

% 最大归一化 Doppler ~ alpha_max
nu_max = alpha_max;

% 按 AFDM 论文中的条件构造一个非零 c1，避免退化成 OFDM
c1 = (2*(nu_max + xi) + 1) / (2*N);   % 只是满足条件的一种选取
c2 = 1/(2*N);                         % 论文中常用的 c2

Lambda1 = diag(exp(1j*2*pi*c1*(n.^2)));
Lambda2 = diag(exp(1j*2*pi*c2*(n.^2)));

% AFDM 的 DAFT 矩阵 (分析变换)
A_afdm = Lambda2 * F * Lambda1;

% ---------- 3) OCDM：DFnT ----------
A_ocdm = build_dfn_matrix(N);

% ---------- 4) OTFS：2D ISFFT 变换矩阵 ----------
A_otfs = build_otfs_matrix(K, L);

A_all    = {A_ofdm, A_afdm, A_ocdm, A_otfs};
name_all = {'OFDM','AFDM','OCDM','OTFS'};
nWave    = numel(A_all);

ber = zeros(nWave, N_SNR);

%% ================= 外层 SNR 循环 =================
for iSNR = 1:N_SNR
    SNRlin = 10^(SNRdB(iSNR)/10);   % 线性 SNR
    N0     = 1 / SNRlin;            % 因为 QPSK Es=1 且 A 幺正

    % ---- 高 SNR 段使用更多帧数 ----
    if SNRdB(iSNR) >= 18
        Nframe_cur = Nframe_hi;
    else
        Nframe_cur = Nframe_base;
    end

    err_counts = zeros(nWave, 1);
    bit_count  = 0;

    %% -------- Monte-Carlo 帧循环 --------
    for frm = 1:Nframe_cur
        % 1) 比特 & QPSK 调制（共用一份）
        bits = randi([0 1], N*Nb, 1);
        x    = qpsk_mod(bits);          % N x 1，平均功率 Es=1

        % 2) 生成一条 LTV 信道（所有波形共用）
        %    时延：0,1,...,P-1
        l = (0:P-1).';

        %    Doppler：Jakes 型，大致在 [-alpha_max, +alpha_max]
        theta      = -pi + 2*pi*rand(P,1);
        alpha_real = alpha_max * cos(theta);   % 连续 Doppler
        fi         = alpha_real / N;           % 归一化 (cycle/sample)

        %    Rayleigh 增益
        h = (randn(P,1) + 1j*randn(P,1))/sqrt(2*P);

        % 3) 构造去 CP 后的等效时域信道矩阵 H (N x N)
        H = build_LTV_matrix(N, Lcp, h, l, fi);

        % 4) 对每种波形分别仿真
        for iw = 1:nWave
            A = A_all{iw};

            % 4.1 波形调制：时域发送信号
            s = A' * x;                       % N x 1
            % 4.2 加 CP
            s_cp = [s(end-Lcp+1:end); s];     % (N+Lcp) x 1

            % 4.3 通过 LTV 信道（无噪声）
            r_cp_clean = ltv_channel(s_cp, h, l, fi);
            r_clean    = r_cp_clean(Lcp+1:Lcp+N);   % 去 CP

            % 4.4 加 AWGN 噪声
            noise = sqrt(N0/2) * (randn(N,1) + 1j*randn(N,1));
            r     = r_clean + noise;

            % 4.5 变换到"符号域"
            y  = A * r;                 % N x 1
            He = A * H * A';            % N x N 等效信道

            % 4.6 MMSE 检测
            sigma2 = N0;                % 噪声方差
            G      = (He' * He + sigma2*eye(N)) \ (He');
            x_hat  = G * y;

            % 4.7 QPSK 判决 & 误比特统计
            bits_hat = qpsk_demod(x_hat);
            err_counts(iw) = err_counts(iw) + sum(bits_hat ~= bits);
        end

        bit_count = bit_count + numel(bits);
    end

    ber(:, iSNR) = err_counts / bit_count;

    % 打印当前 SNR 的 BER，方便检查
    fprintf('SNR = %2d dB (frames=%5d): ', SNRdB(iSNR), Nframe_cur);
    for iw = 1:nWave
        fprintf('%s %.3e  ', name_all{iw}, ber(iw,iSNR));
    end
    fprintf('\n');
end

%% ================= 画图前做轻微平滑 =================
ber_smooth = ber;                % 拷贝一份
w = [1 2 1] / 4;                 % 简单 3 点平滑核 [0.25 0.5 0.25]

for iw = 1:nWave
    b  = ber(iw,:);              % 原始 BER
    bs = conv(b, w, 'same');     % 卷积平滑
    ber_smooth(iw,:) = bs;
end

%% ================= 画瀑布形 BER 曲线 =================
figure;
semilogy(SNRdB, ber_smooth(1,:),'-o','LineWidth',1.5); hold on;
semilogy(SNRdB, ber_smooth(2,:),'-s','LineWidth',1.5);
semilogy(SNRdB, ber_smooth(3,:),'-^','LineWidth',1.5);
semilogy(SNRdB, ber_smooth(4,:),'-d','LineWidth',1.5);
grid on;
xlabel('SNR (dB)');
ylabel('BER');
legend(name_all,'Location','southwest');
title(sprintf('OFDM / AFDM / OCDM / OTFS over LTV channel, P = %d', P));
axis([min(SNRdB) max(SNRdB) 1e-5 1]);
set(gca,'YMinorGrid','on');
