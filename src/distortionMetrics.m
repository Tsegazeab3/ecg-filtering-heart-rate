function m = distortionMetrics(xref, xn, y, ref, fs)
% DISTORTIONMETRICS  Compare processed signal y with clean reference xref (noisy input xn).
%   PRD (%), SNR improvement (dB), correlation, R-amplitude error (%), ST shift (mV).
%   PRD and SNRi use mean-removed signals.
xref = xref(:); xn = xn(:); y = y(:);
% mean-removed errors: removing a DC offset is not counted as distortion
ein = xn - xref; ein = ein - mean(ein); eout = y - xref; eout = eout - mean(eout);
m.PRD  = 100 * sqrt(sum(eout.^2) / sum((xref - mean(xref)).^2));
m.SNRi = 10 * log10(sum(ein.^2) / max(sum(eout.^2), eps));
c = corrcoef(xref, y); m.rho = c(1,2);
n = numel(xref); w50 = round(0.05*fs); ae = zeros(0,1); st = zeros(0,1);
a1 = round(0.08*fs); b1 = round(0.12*fs);
for k = 1:numel(ref)
    r = ref(k);
    if r - w50 < 1 || r + b1 > n || r - b1 < 1, continue; end
    ar = max(xref(r-w50:r+w50)); ay = max(y(r-w50:r+w50));
    ae(end+1,1) = abs(ay - ar) / abs(ar) * 100; %#ok<AGROW>
    d = y - xref;
    st(end+1,1) = mean(d(r+a1:r+b1)) - mean(d(r-b1:r-a1)); %#ok<AGROW>
end
m.RampErrPct = mean(ae); m.STshift_mV = mean(st);
end
