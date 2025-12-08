clc; clear; close all;

M_list  = [4 16 64 256];          % Different QAM orders
EbN0_dB = 0:2:20;                 % 0–20 dB is enough to illustrate the trend

figure;
hold on; grid on;

for idx = 1:length(M_list)
    M = M_list(idx);
    k = log2(M);

    % Convert Eb/N0 to Es/N0
    EsN0_dB = EbN0_dB + 10*log10(k);

    ber = berawgn(EsN0_dB, 'qam', M, 'nondiff');

    semilogy(EbN0_dB, ber, '-o', ...
        'LineWidth', 1.5, ...
        'MarkerSize', 6, ...
        'DisplayName', sprintf('%d-QAM', M));
end

xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('Theoretical BER Comparison of Different QAM Orders over AWGN Channel');

% Place the legend in the top-right corner, or outside the plot
legend('show', 'Location', 'northeast');
% legend('show', 'Location', 'eastoutside');   % Use this if you prefer the legend outside the axes

% Show only the meaningful region
axis([0 20 1e-5 1]);    % Adjust the lower bound of the y-axis for better visibility

grid on;
hold off;
