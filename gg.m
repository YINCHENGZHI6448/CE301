%% test_awgn_ofdm_single.m
clear; clc; close all;

N      = 64;
Nbps   = 2;            % QPSK
SNRdB  = 0:2:20;
N_SNR  = numel(SNRdB);
Nframe = 1000;

ber = zeros(1, N_SNR);

%% 0. 无噪声自检
bits0 = randi([0 1], N*Nbps, 1);
x0    = qpsk_mod(bits0);
s0    = ifft(x0, N);
r0    = s0;
y0    = fft(r0, N);
bits0_hat = qpsk_demod(y0);
err0  = sum(bits0_hat ~= bits0);
fprintf('无噪声自检：错误比特数 = %d（应该是 0）\n', err0);

%% 1. SNR 扫描
for iSNR = 1:N_SNR
    SNRlin = 10^(SNRdB(iSNR)/10);
    err = 0; tot = 0;

    for frm = 1:Nframe
        % 1) 比特 & QPSK
        bits = randi([0 1], N*Nbps, 1);
        x    = qpsk_mod(bits);

        % 2) IFFT
        s = ifft(x, N);

        % 3) 加噪声（按 SNR 控制 N0）
        Es = mean(abs(s).^2);
        N0 = Es / SNRlin;
        noise = sqrt(N0/2) * (randn(N,1)+1j*randn(N,1));
        r = s + noise;

        % 4) FFT + 解调
        y = fft(r, N);
        bits_hat = qpsk_demod(y);

        err = err + sum(bits_hat ~= bits);
        tot = tot + numel(bits);
    end

    ber(iSNR) = err / tot;
    fprintf('SNR = %2d dB, BER = %.3e\n', SNRdB(iSNR), ber(iSNR));
end

%% 2. 画图
figure;
semilogy(SNRdB, ber, '-o', 'LineWidth', 1.5);
grid on;
xlabel('SNR (dB)');
ylabel('BER');
title('OFDM + QPSK over AWGN');
ylim([1e-4 1]);
set(gca,'YMinorGrid','on');
