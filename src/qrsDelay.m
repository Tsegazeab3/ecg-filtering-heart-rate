function dMs = qrsDelay(xref, y, ref, fs)
% QRSDELAY  Median shift (ms) of the local R maximum of y relative to xref (positive = y later).
n = numel(xref); w = round(0.1*fs); d = zeros(0,1);
for k = 1:numel(ref)
    r = ref(k);
    if r-w < 1 || r+w > n, continue; end
    [~, i1] = max(xref(r-w:r+w)); [~, i2] = max(y(r-w:r+w));
    d(end+1,1) = i2 - i1; %#ok<AGROW>
end
dMs = median(d) / fs * 1000;
end
