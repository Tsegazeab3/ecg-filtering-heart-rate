function loc = findPeaksLite(x, minDist, minHeight)
% FINDPEAKSLITE  Local maxima above minHeight, at least minDist samples apart (highest wins).
%   Portable replacement for findpeaks(..,'MinPeakHeight',..,'MinPeakDistance',..).
x = x(:); n = numel(x);
if n < 3, loc = zeros(0,1); return; end
isPk = [false; x(2:end-1) > x(1:end-2) & x(2:end-1) >= x(3:end); false];
cand = find(isPk & x >= minHeight);
[~, o] = sort(x(cand), 'descend'); cand = cand(o);
blocked = false(n, 1); keep = false(numel(cand), 1);
for i = 1:numel(cand)
    c = cand(i);
    if blocked(c), continue; end
    keep(i) = true;
    blocked(max(1, c-minDist+1):min(n, c+minDist-1)) = true;
end
loc = sort(cand(keep));
end
