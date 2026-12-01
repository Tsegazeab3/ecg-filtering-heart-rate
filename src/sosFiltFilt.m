function y = sosFiltFilt(sos, x)
% SOSFILTFILT  Zero-phase filtering with a biquad cascade (forward-backward, odd-reflection padding).
x = x(:); n = numel(x);
pad = min(n - 1, 3 * 360 * 5);                       % ~15 s of padding at 360 Hz is plenty
xp = [2*x(1) - x(pad+1:-1:2); x; 2*x(end) - x(end-1:-1:end-pad)];
% initialise states for the step response so transients at the edges are small
y = sosApply(sos, xp);
y = flipud(sosApply(sos, flipud(y)));
y = y(pad+1:pad+n);
end
