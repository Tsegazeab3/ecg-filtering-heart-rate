function [bpm, tc] = bpmWindows(peaks, n, fs, win)
% BPMWINDOWS  Heart rate in non-overlapping windows of win seconds: 60 / median(valid RR). NaN if < 3 beats.
nw = floor(n / (win*fs)); bpm = nan(nw, 1); tc = ((0:nw-1)' + 0.5) * win;
peaks = peaks(:);
for k = 1:nw
    a = (k-1)*win*fs; b = k*win*fs;
    p = peaks(peaks > a & peaks <= b);
    if numel(p) < 3, continue; end
    [rr, ok] = cleanRR(p, fs);
    if any(ok), bpm(k) = 60 / median(rr(ok)); end
end
end
