function [peaks, xc] = runDetector(method, xn, fs, o)
% RUNDETECTOR  Full pipeline: cleaning chain (HP -> notch -> LP) followed by a detector.
%   method: 'simple' | 'pt' | 'wavelet'.  o: hpFc, notchF, notchQ, lpFc, causal, adaptiveMains.
%   o.adaptiveMains = true replaces the fixed notch by the frequency-tracking LMS canceller.
if ~isfield(o, 'causal'), o.causal = false; end
if isfield(o, 'adaptiveMains') && o.adaptiveMains && ~isempty(o.notchF)
    fi = trackMains(xn, fs, o.notchF, 2);
    xn = lmsNotch(xn, fi, fs, 0.02);
    o.notchF = [];
end
sos = ecgChainSOS(fs, o);
if o.causal, xc = sosApply(sos, xn); else, xc = sosFiltFilt(sos, xn); end
switch method
    case 'simple',  peaks = detectSimple(xc, fs);
    case 'pt',      peaks = panTompkins(xc, fs, o.causal);
    case 'wavelet', peaks = detectWavelet(xc, fs);
    otherwise, error('runDetector:method', 'unknown detector %s', method);
end
end
