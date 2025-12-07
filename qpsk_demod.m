function bits = qpsk_demod(s)
% 与 qpsk_mod 完全匹配的硬判决解调
% 判决规则：
%   实部 >= 0 -> b1 = 0，否则 1
%   虚部 >= 0 -> b2 = 0，否则 1

s = s(:) * sqrt(2);    % 把幅度放大回来，方便按符号判决

b1 = real(s) < 0;      % MSB
b2 = imag(s) < 0;      % LSB

bits = reshape([b1.'; b2.'], [], 1);
end
