function [rr, ok] = cleanRR(peaks, fs)
% CLEANRR  RR intervals (s) and a validity mask: 0.3-2 s and within 30 % of the 5-point running median.
rr = diff(peaks(:)) / fs;
if isempty(rr), ok = false(0,1); return; end
med = movmedian(rr, 5);
ok = rr > 0.3 & rr < 2 & abs(rr - med) < 0.3 * med;
end
