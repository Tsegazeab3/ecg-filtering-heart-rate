function [f0, prom] = estimateMains(x, fs, band)
% ESTIMATEMAINS  Locate the strongest narrow spectral line inside band = [lo hi] Hz.
%   prom = peak power / median power of its +/-1..3 Hz neighbourhood (> about 10 means a real line;
%   1 if the maximum sits on the edge of the search band).
if nargin < 3, band = [45 65]; end
nwin = 2^floor(log2(min(numel(x), 16*fs)));
[P, f] = psdWelch(x, fs, nwin, round(nwin/2), nwin);
m = find(f >= band(1) & f <= band(2));
[~, j] = max(P(m)); k = m(j);
nb = find((f >= f(k)-3 & f <= f(k)-1) | (f >= f(k)+1 & f <= f(k)+3));      % spectral neighbourhood
prom = P(k) / max(median(P(nb)), eps);
if j <= 2 || j >= numel(m) - 1, prom = 1; end                              % peak on the band edge: not a line
if k > 1 && k < numel(P)                       % parabolic interpolation on log spectrum
    a = log(P(k-1)); b = log(P(k)); c = log(P(k+1));
    d = 0.5 * (a - c) / (a - 2*b + c);
else
    d = 0;
end
f0 = f(k) + d * (f(2) - f(1));
end
