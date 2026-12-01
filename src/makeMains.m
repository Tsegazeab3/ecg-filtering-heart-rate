function m = makeMains(n, fs, f0, amp, driftHz, driftPeriodSec)
% MAKEMAINS  Power-line interference with optional slow frequency drift (f0 +/- driftHz).
t = (0:n-1)' / fs;
fi = f0 + driftHz * sin(2*pi*t/driftPeriodSec);
m = amp * sin(2*pi*cumsum(fi)/fs);
end
