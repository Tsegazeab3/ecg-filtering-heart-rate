function fi = trackMains(x, fs, f0nom, blockSec)
% TRACKMAINS  Instantaneous mains frequency (Hz, one value per sample) from block-wise spectral peaks.
%   Block length blockSec (default 4 s), hop = half a block, peak searched within f0nom +/- 1.5 Hz.
if nargin < 4, blockSec = 4; end
x = x(:); n = numel(x); L = round(blockSec * fs); hop = round(L/2);
starts = 1:hop:max(1, n - L + 1); tc = zeros(numel(starts),1); fe = zeros(numel(starts),1);
for k = 1:numel(starts)
    seg = x(starts(k):min(n, starts(k)+L-1));
    fe(k) = estimateMains(seg, fs, [f0nom-1.5, f0nom+1.5]);
    tc(k) = starts(k) + numel(seg)/2;
end
if numel(tc) == 1, fi = fe(1) * ones(n,1); else, fi = interp1(tc, fe, (1:n)', 'linear', 'extrap'); end
fi = min(max(fi, f0nom-1.5), f0nom+1.5);
end
