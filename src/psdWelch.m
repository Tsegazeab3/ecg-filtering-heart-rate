function [P, f] = psdWelch(x, fs, nwin, noverlap, nfft)
% PSDWELCH  Welch PSD (Hann window, one-sided, units^2/Hz). Portable MATLAB/Octave.
if nargin < 5, nfft = nwin; end
x = x(:) - mean(x);
w = 0.5 - 0.5*cos(2*pi*(0:nwin-1)'/nwin);
step = nwin - noverlap; nseg = floor((numel(x) - nwin) / step) + 1;
if nseg < 1, error('psdWelch:short', 'signal shorter than window'); end
U = sum(w.^2); P = zeros(nfft/2+1, 1);
for k = 1:nseg
    seg = x((k-1)*step + (1:nwin)) .* w;
    X = fft(seg, nfft);
    p = abs(X(1:nfft/2+1)).^2 / (fs*U);
    p(2:end-1) = 2*p(2:end-1);
    P = P + p;
end
P = P / nseg; f = (0:nfft/2)' * fs / nfft;
end
