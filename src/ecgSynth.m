function [x, ref] = ecgSynth(fs, dur, hr, seed)
% ECGSYNTH  Synthetic ECG (sum-of-Gaussians PQRST) with known R-peak positions.
%   Used for self-tests and as an offline fallback when PhysioNet is unreachable.
if nargin < 4, seed = 1; end
seedRNG(seed);
n = round(dur * fs); x = zeros(n, 1);
rrMean = 60 / hr; t = 0.5; beats = zeros(0,1);
while t < dur - 0.6
    beats(end+1,1) = t; %#ok<AGROW>
    rr = rrMean * (1 + 0.05*sin(2*pi*0.25*t) + 0.03*randn);
    t = t + max(0.4, rr);
end
% [offset(s) amplitude(mV) sigma(s)] for P Q R S T
w  = [-0.20 0.12 0.025; -0.035 -0.12 0.010; 0 1.0 0.011; 0.035 -0.20 0.011; 0.26 0.30 0.045];
half = round(0.5 * fs); tt = (-half:half)' / fs;
tmpl = zeros(size(tt));
for k = 1:5
    tmpl = tmpl + w(k,2) * exp(-(tt - w(k,1)).^2 / (2*w(k,3)^2));
end
ref = round(beats * fs) + 1;
for k = 1:numel(ref)
    i0 = ref(k) - half; i1 = ref(k) + half;
    a = max(1, i0); b = min(n, i1);
    x(a:b) = x(a:b) + (1 + 0.05*randn) * tmpl((a-i0+1):(b-i0+1));
end
end
