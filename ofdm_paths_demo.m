%% Effect of different number of paths in an OFDM BPSK system (robust version)
clc; clear; close all;

%% System parameters
Nfft   = 64;              % FFT size / number of subcarriers
Ncp    = 8;               % CP length (fixed)
M      = 2;               % BPSK
SNRdB  = 0:2:20;          % Eb/N0 range (dB)
numSNR = length(SNRdB);
numSym = 1000;            % number of OFDM symbols per SNR

L_vec  = [1 3 5 10];      % different numbers of paths to compare
numL   = length(L_vec);

BER = zeros(numL, numSNR);    % each row: one L, each column: one SNR

%% Main simulation
for iL = 1:numL
    L = L_vec(iL);  % current number of paths
    
    % simple exponential power delay profile (normalized)
    pdp = exp(-(0:L-1));      % 1, e^-1, e^-2, ...
    pdp = pdp / sum(pdp);     % normalize total power to 1
    
    for iS = 1:numSNR
        EbN0_lin = 10^(SNRdB(iS)/10);
        
        % time-domain complex noise variance so that each subcarrier sees Eb/N0
        sigma2_t = 1 / (Nfft * EbN0_lin);
        
        errBits = 0;                  % scalar
        totBits = numSym * Nfft;      % total bits for this (L, SNR)
        
        for nSym = 1:numSym
            %% 1) Generate bits and BPSK-modulate in frequency domain
            bits = randi([0 1], Nfft, 1);   % Nfft x 1 (column)
            bits = bits(:);                 % force column
            Xk   = pskmod(bits, M, 0);      % same shape as bits
            Xk   = Xk(:);                   % force column (Nfft x 1)
            
            %% 2) IFFT + CP
            xn  = ifft(Xk, Nfft);           % Nfft x 1
            xn  = xn(:);                    % force column
            xcp = [xn(end-Ncp+1:end); xn];  % (Nfft+Ncp) x 1
            xcp = xcp(:);                   % force column
            
            %% 3) Multipath Rayleigh channel with L taps
            h = (randn(L,1) + 1i*randn(L,1)) / sqrt(2);  % L x 1
            h = h(:);                                   % force column
            h = h .* sqrt(pdp(:));                     % apply PDP, L x 1
            
            ycp = filter(h, 1, xcp);                   % column
            ycp = ycp(:);                              % force column
            
            %% 4) Add AWGN noise (controlled, same sigma2_t for all L)
            noise = sqrt(sigma2_t/2) * ...
                    (randn(size(ycp)) + 1i*randn(size(ycp)));
            ycp = ycp + noise;
            
            %% 5) Remove CP and FFT
            yn = ycp(Ncp+1 : Ncp+Nfft);   % Nfft samples
            yn = yn(:);                   % Nfft x 1
            Yk = fft(yn, Nfft);           % Nfft x 1 (column)
            Yk = Yk(:);
            
            %% 6) Frequency-domain equalization (ZF)
            Hk = fft(h, Nfft);            % Nfft x 1
            Hk = Hk(:);
            Hk(abs(Hk) < 1e-6) = 1e-6;    % avoid division by zero
            Xk_hat = Yk ./ Hk;            % Nfft x 1
            Xk_hat = Xk_hat(:);
            
            %% 7) Demodulate and accumulate bit errors
            bits_hat = pskdemod(Xk_hat, M, 0);   % same size as Xk_hat
            bits_hat = bits_hat(:);             % force column
            
            % safety check: lengths must match
            if numel(bits) ~= numel(bits_hat)
                error('Length mismatch: bits = %d, bits_hat = %d', ...
                      numel(bits), numel(bits_hat));
            end
            
            % scalar error count
            errBits = errBits + sum(bits ~= bits_hat);
        end
        
        % scalar BER for this (L, SNR)
        BER(iL, iS) = errBits / totBits;
        fprintf('L = %2d, SNR = %2d dB, BER = %.3e\n', ...
                L, SNRdB(iS), BER(iL, iS));
    end
end

%% Plot BER vs SNR for different number of paths
figure;
for iL = 1:numL
    semilogy(SNRdB, BER(iL,:), '-o', 'LineWidth', 1.5); hold on;
end
grid on;
xlabel('E_b/N_0 (dB)');
ylabel('BER');
legendStr = arrayfun(@(x) sprintf('%d paths', x), L_vec, 'UniformOutput', false);
legend(legendStr, 'Location', 'southwest');
title(sprintf('OFDM BPSK over Rayleigh channels with different number of paths (N_{cp} = %d)', Ncp));
ylim([1e-5 1]);
xlim([min(SNRdB) max(SNRdB)]);
