function s = qpsk_mod(bits)
% QPSK Gray 映射，平均符号能量 Es = 1
% 对应关系：
%   00 ->  1 + j
%   01 ->  1 - j
%   10 -> -1 + j
%   11 -> -1 - j

bits = bits(:);
if mod(numel(bits), 2) ~= 0
    error('Number of bits must be even for QPSK.');
end

b = reshape(bits, 2, []).';   % 每行一个符号的 2 bit

const = [ 1+1j;   % 00
          1-1j;   % 01
         -1+1j;   % 10
         -1-1j ]; % 11

const = const / sqrt(2);      % 归一化到 Es = 1

idx = b(:,1)*2 + b(:,2) + 1;  % 00->1, 01->2, 10->3, 11->4
s = const(idx);
end
