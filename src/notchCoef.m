function [b, a] = notchCoef(f0, fs, Q)
% NOTCHCOEF  Second-order IIR notch (same design as iirnotch): -3 dB bandwidth = f0/Q.
w0 = 2*pi*f0/fs; bw = w0/Q; beta = tan(bw/2);
b = [1 -2*cos(w0) 1] / (1 + beta);
a = [1 -2*cos(w0)/(1+beta) (1-beta)/(1+beta)];
end
