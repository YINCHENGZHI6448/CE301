%% OFDM + BPSK: ideal AWGN & multipath Rayleigh (controlled experiment)
clc; clear; close all;

%%================== Parameter settings ==================%%
SNRdB   = 0:2:20;            % Eb/N0 (dB)
numSNR  = length(SNRdB);
numBits_sc = 1e5;            % number of bits for single-carrier simulation

% OFDM parameters (shared by Part2 & Part3)
Nfft   = 64;                 % number of subcarriers / FFT size
Ncp    = 16;                 % CP length
numSym = 2000;               % number of OFDM symbols per SNR point

%%================== Part1: single-carrier BPSK + AWGN ==================%%
BER_th = zeros(1, numSNR);   % theoretical BER
BER_sc = zeros(1, numSNR);   % simulated single-carrier BER

for i = 1:numSNR
    EbN0_lin = 10^(SNRdB(i)/10);
    
    % theoretical BPSK + AWGN
    BER_th(i) = qfunc( sqrt(2*EbN0_lin) );
    
    % simulated single-carrier BPSK + AWGN
    sigma2 = 1/(2*EbN0_lin);                 % variance of real noise
    bits   = randi([0 1], numBits_sc, 1);
    s      = 2*bits - 1;                     % 0->-1, 1->+1
    
    noise  = sqrt(sigma2) * randn(size(s));  % N(0, sigma2)
    r      = s + noise;
    
    bits_hat   = r > 0;
    BER_sc(i)  = sum(bits ~= bits_hat) / numBits_sc;
end

%%================== Part2: OFDM + BPSK + AWGN ==================%%
BER_ofdm_awgn = zeros(1, numSNR);

for i = 1:numSNR
    EbN0_lin = 10^(SNRdB(i)/10);
    
    % key: time-domain complex noise variance = 1 / (Nfft * EbN0)
    sigma2_t = 1 / (Nfft * EbN0_lin);
    
    errBits = 0;
    totBits = numSym * Nfft;         % each OFDM symbol carries Nfft BPSK bits
    
    for n = 1:numSym
        % 1) generate bits
        bits = randi([0 1], Nfft, 1);
        
        % 2) BPSK in frequency domain
        Xk = pskmod(bits, 2, 0);    % 0/1 -> BPSK
        
        % 3) IFFT + CP
        xn  = ifft(Xk, Nfft);
        xcp = [xn(end-Ncp+1:end); xn];
        
        % 4) AWGN channel
        noise = sqrt(sigma2_t/2) * ...
                (randn(size(xcp)) + 1i*randn(size(xcp)));
        ycp   = xcp + noise;
        
        % 5) remove CP + FFT
        yn = ycp(Ncp+1 : Ncp+Nfft);
        Yk = fft(yn, Nfft);
        
        % 6) Hk = 1, no equalization
        Xk_hat = Yk;
        
        % 7) demodulation
        bits_hat = pskdemod(Xk_hat, 2, 0);
        
        % 8) count bit errors
        errBits = errBits + sum(bits ~= bits_hat);
    end
    
    BER_ofdm_awgn(i) = errBits / totBits;
    fprintf('SNR = %2d dB, OFDM+BPSK+AWGN BER = %.3e\n', ...
        SNRdB(i), BER_ofdm_awgn(i));
end

%%================== Part3: OFDM + BPSK + multipath Rayleigh ==================%%
L     = 5;                        % number of channel taps
p_db  = [0 -3 -6 -9 -12];         % power delay profile (dB)
p_lin = 10.^(p_db/10);
p_lin = p_lin / sum(p_lin);       % normalize, total power = 1

BER_ofdm_ray = zeros(1, numSNR);

for i = 1:numSNR
    EbN0_lin = 10^(SNRdB(i)/10);
    
    % controlled variable: noise variance is identical to the AWGN case
    sigma2_t = 1 / (Nfft * EbN0_lin);
    
    errBits = 0;
    totBits = numSym * Nfft;
    
    for n = 1:numSym
        % 1) generate bits
        bits = randi([0 1], Nfft, 1);
        
        % 2) BPSK in frequency domain
        Xk = pskmod(bits, 2, 0);
        
        % 3) IFFT + CP
        xn  = ifft(Xk, Nfft);
        xcp = [xn(end-Ncp+1:end); xn];
        
        % 4) multipath Rayleigh channel (time-domain convolution)
        h_taps = (randn(L,1) + 1i*randn(L,1))/sqrt(2);
        h_taps = h_taps .* sqrt(p_lin(:));
        
        ycp = filter(h_taps, 1, xcp);
        
        % 5) add AWGN (same sigma2_t)
        noise = sqrt(sigma2_t/2) * ...
                (randn(size(ycp)) + 1i*randn(size(ycp)));
        ycp = ycp + noise;
        
        % 6) remove CP + FFT
        yn = ycp(Ncp+1 : Ncp+Nfft);
        Yk = fft(yn, Nfft);
        
        % 7) frequency-domain equalization (MMSE, more stable than pure ZF)
        Hk = fft(h_taps, Nfft);
        Hk(abs(Hk) < 1e-6) = 1e-6;
        
        % approximate frequency-domain noise variance ≈ Nfft * sigma2_t
        sigma2_f = Nfft * sigma2_t;
        Xk_hat = (conj(Hk) ./ (abs(Hk).^2 + sigma2_f)) .* Yk;
        
        % 8) demodulation
        bits_hat = pskdemod(Xk_hat, 2, 0);
        
        % 9) count bit errors
        errBits = errBits + sum(bits ~= bits_hat);
    end
    
    BER_ofdm_ray(i) = errBits / totBits;
    fprintf('SNR = %2d dB, OFDM+BPSK+Rayleigh BER = %.3e\n', ...
        SNRdB(i), BER_ofdm_ray(i));
end

%%================== Plot final comparison figure ==================%%
figure;
semilogy(SNRdB, BER_th,        'k--', 'LineWidth', 1.8); hold on;
semilogy(SNRdB, BER_sc,        'b.-', 'LineWidth', 1.5);
semilogy(SNRdB, BER_ofdm_awgn, 'ro-', 'LineWidth', 1.5);
semilogy(SNRdB, BER_ofdm_ray,  'gs-', 'LineWidth', 1.5);
grid on;
xlabel('E_b/N_0 (dB)');
ylabel('BER');
legend('Theoretical single-carrier BPSK+AWGN', ...
       'Simulated single-carrier BPSK+AWGN', ...
       'OFDM+BPSK+AWGN (IFFT+CP)', ...
       'OFDM+BPSK+Multipath Rayleigh', ...
       'Location','southwest');
title('Controlled experiment: impact of AWGN vs multipath Rayleigh on OFDM BPSK BER');
ylim([1e-5 1]);
xlim([min(SNRdB) max(SNRdB)]);
