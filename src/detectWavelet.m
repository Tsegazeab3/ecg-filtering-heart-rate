function loc = detectWavelet(xc, fs)
% DETECTWAVELET  QRS detection from the quadratic-spline dyadic wavelet transform (a trous, Mallat/Martinez).
%   Uses scale 2^3: R peak = zero crossing between a positive and a negative modulus maximum.
xc = xc(:); n = numel(xc); k = 3;
h = [1 3 3 1] / 8; g = [2 -2];
sm = xc;
for j = 1:k-1                                        % smooth with h at scales 2^0 .. 2^(k-2)
    hj = zeros(1, (numel(h)-1)*2^(j-1) + 1); hj(1:2^(j-1):end) = h;
    sm = filter(hj, 1, sm);
end
gk = zeros(1, (numel(g)-1)*2^(k-1) + 1); gk(1:2^(k-1):end) = g;
wk = filter(gk, 1, sm);
dly = 0; for j = 1:k-1, dly = dly + 1.5 * 2^(j-1); end
dly = round(dly + 0.5 * 2^(k-1));
wk = [wk(dly+1:end); zeros(dly, 1)];                 % compensate the filter delay
a = abs(wk);
thr = 0.25 * percentileLite(a, 99);
cand = findPeaksLite(a, round(0.2*fs), thr);
loc = zeros(0,1); half = round(0.06*fs);
for i = 1:numel(cand)
    c = cand(i); lo = max(1, c-half); hi = min(n-1, c+half);
    seg = wk(lo:hi+1); zc = find(seg(1:end-1) .* seg(2:end) < 0);
    if isempty(zc), loc(end+1,1) = c; %#ok<AGROW>
    else
        [~, j] = min(abs((lo + zc - 1) - c)); loc(end+1,1) = lo + zc(j) - 1; %#ok<AGROW>
    end
end
% polish onto the local extremum of the cleaned signal
for i = 1:numel(loc)
    a1 = max(1, loc(i) - round(0.05*fs)); b1 = min(n, loc(i) + round(0.05*fs));
    seg = xc(a1:b1); [~, j] = max(abs(seg - median(seg))); loc(i) = a1 + j - 1;
end
loc = unique(loc);
end
