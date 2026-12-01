function [qrs, info] = panTompkins(xc, fs, causal)
% PANTOMPKINS  Pan-Tompkins QRS detector (band-pass, derivative, squaring, moving-window
%   integration, adaptive dual thresholds, refractory period, T-wave check, search-back).
%   xc     : cleaned ECG (column)
%   causal : false (default) zero-phase band-pass and centred integrator (offline);
%            true   causal band-pass and trailing integrator (streaming-like, has delay)
%   info.mwiPeaks : integrator peak positions (decision instants, before R refinement)
if nargin < 3, causal = false; end
xc = xc(:); n = numel(xc);
sos = butterSOS(2, [5 15], fs, 'bandpass');
if causal, xb = sosApply(sos, xc); else, xb = sosFiltFilt(sos, xc); end
d  = filter([1 2 0 -2 -1] * fs / 8, 1, xb);          % five-point derivative
d  = [d(3:end); zeros(2,1)];                         % remove the 2-sample derivative delay
s  = d.^2;
w  = max(2, round(0.15 * fs));
mwi = filter(ones(w,1)/w, 1, s);
if ~causal
    sh = floor(w/2); mwi = [mwi(sh+1:end); zeros(sh,1)];
end
loc = findPeaksLite(mwi, round(0.2*fs), 0); pk = mwi(loc);
init = mwi(1:min(n, 2*fs));
SPKI = 0.25 * max(init); NPKI = 0.5 * mean(init); THR = NPKI + 0.25*(SPKI - NPKI);
qrs = zeros(0,1); qv = zeros(0,1); RRavg = 0.8 * fs; rrHist = zeros(0,1);
slope = @(c) max(abs(d(max(1, c-w):min(n, c))));
for i = 1:numel(loc)
    % search-back: no beat for 166% of the average RR -> re-examine rejected candidates
    if ~isempty(qrs) && loc(i) - qrs(end) > 1.66*RRavg
        m = find(loc > qrs(end) + round(0.2*fs) & loc < loc(i) - round(0.2*fs));
        if ~isempty(m)
            [mv, jm] = max(pk(m));
            if mv > 0.5 * THR
                rrHist(end+1,1) = loc(m(jm)) - qrs(end); %#ok<AGROW>
                qrs(end+1,1) = loc(m(jm)); qv(end+1,1) = mv; %#ok<AGROW>
                SPKI = 0.25*mv + 0.75*SPKI;
                RRavg = mean(rrHist(max(1,end-7):end));
                THR = NPKI + 0.25*(SPKI - NPKI);
            end
        end
    end
    accept = pk(i) > THR;
    if accept && ~isempty(qrs) && loc(i) - qrs(end) < round(0.36*fs)
        if slope(loc(i)) < 0.5 * slope(qrs(end)), accept = false; end   % looks like a T wave
    end
    if accept
        if ~isempty(qrs), rrHist(end+1,1) = loc(i) - qrs(end); end %#ok<AGROW>
        qrs(end+1,1) = loc(i); qv(end+1,1) = pk(i); %#ok<AGROW>
        SPKI = 0.125*pk(i) + 0.875*SPKI;
        if ~isempty(rrHist), RRavg = mean(rrHist(max(1,end-7):end)); end
    else
        NPKI = 0.125*pk(i) + 0.875*NPKI;
    end
    THR = NPKI + 0.25*(SPKI - NPKI);
end
[qrs, o] = sort(qrs); %#ok<ASGLU>
info.mwiPeaks = qrs;
% refine each detection to the R peak on the cleaned signal
r = zeros(size(qrs));
for k = 1:numel(qrs)
    if causal, a = max(1, qrs(k) - round(0.25*fs)); b = qrs(k);
    else,      a = max(1, qrs(k) - round(0.13*fs)); b = min(n, qrs(k) + round(0.05*fs)); end   % wide (ventricular) beats peak earlier than the integrator maximum
    seg = xc(a:b); [~, j] = max(abs(seg - median(seg))); r(k) = a + j - 1;
end
% merge duplicates created by refinement (keep the first within the refractory period)
if ~isempty(r)
    keep = true(size(r));
    for k = 2:numel(r), if r(k) - r(find(keep(1:k-1), 1, 'last')) < round(0.2*fs), keep(k) = false; end, end
    r = r(keep);
end
qrs = r;
end
