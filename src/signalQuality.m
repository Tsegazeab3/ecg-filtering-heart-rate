function q = signalQuality(x, peaks, fs, win)
% SIGNALQUALITY  Per-window quality features and a combined score in [0,1].
%   Features: in-band power ratio (5-15 Hz / 0.5-40 Hz), kurtosis, beat-template correlation,
%   RR plausibility. Score = 0.5*tmplCorr + 0.3*rrFrac + 0.2*min(1, bandRatio/0.25).
%   The thresholds are heuristics; tune them on your own data.
x = x(:); n = numel(x); nw = floor(n / (win*fs));
q.bandRatio = nan(nw,1); q.kurt = nan(nw,1); q.tmpl = nan(nw,1); q.rrFrac = nan(nw,1); q.score = nan(nw,1);
half = round(0.25*fs); peaks = peaks(:);
for k = 1:nw
    a = (k-1)*win*fs + 1; b = k*win*fs; seg = x(a:b);
    [P, f] = psdWelch(seg, fs, 2*fs, fs, 2*fs);
    q.bandRatio(k) = bandPower(P, f, 5, 15) / max(bandPower(P, f, 0.5, 40), eps);
    q.kurt(k) = sigKurtosis(seg);
    p = peaks(peaks > a + half & peaks < b - half);
    if numel(p) >= 3
        B = zeros(2*half+1, numel(p));
        for j = 1:numel(p), B(:, j) = x(p(j)-half:p(j)+half) - mean(x(p(j)-half:p(j)+half)); end
        tm = median(B, 2); c = zeros(numel(p), 1);
        for j = 1:numel(p), r = corrcoef(B(:, j), tm); c(j) = r(1,2); end
        q.tmpl(k) = mean(c);
        rr = diff(p) / fs; q.rrFrac(k) = mean(rr > 0.3 & rr < 2 & abs(rr - median(rr)) < 0.3*median(rr));
    else
        q.tmpl(k) = 0; q.rrFrac(k) = 0;
    end
    q.score(k) = 0.5*max(0, q.tmpl(k)) + 0.3*q.rrFrac(k) + 0.2*min(1, q.bandRatio(k)/0.25);
end
end
