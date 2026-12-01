function h = hrvMetrics(rr)
% HRVMETRICS  Time-domain (SDNN, RMSSD, pNN50) and Lomb-Scargle frequency-domain (LF, HF, LF/HF) HRV.
%   rr : cleaned RR intervals in seconds.
rr = rr(:); h.n = numel(rr);
h.meanHR = 60 / mean(rr);
h.SDNN_ms = std(rr) * 1000;
h.RMSSD_ms = sqrt(mean(diff(rr).^2)) * 1000;
h.pNN50 = 100 * mean(abs(diff(rr)) > 0.05);
t = cumsum(rr); f = (0.04:0.005:0.4)';
if numel(rr) >= 20 && t(end) > 60
    P = lombScargle(t, rr, f);
    h.LF = trapz(f(f<=0.15), P(f<=0.15)); h.HF = trapz(f(f>0.15), P(f>0.15));
    h.LFHF = h.LF / max(h.HF, eps);
else
    h.LF = NaN; h.HF = NaN; h.LFHF = NaN;
end
end
