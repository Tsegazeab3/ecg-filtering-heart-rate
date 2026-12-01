function y = medianBaselineRemove(x, fs)
% MEDIANBASELINEREMOVE  Subtract a baseline estimated with two cascaded median filters (200 ms, 600 ms).
odd = @(w) 2*floor(w/2) + 1;
base = medfilt1(medfilt1(x(:), odd(round(0.2*fs))), odd(round(0.6*fs)));
y = x(:) - base;
end
