function y = quantiseSignal(x, bits)
% QUANTISESIGNAL  Uniform signed quantisation of x to the given number of bits over its own peak range.
m = max(abs(x(:))); q = 2^(bits-1) - 1;
y = round(x / m * q) * m / q;
end
