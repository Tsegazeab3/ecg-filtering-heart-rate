function [e, W] = lmsNotch(x, f0, fs, mu, mode)
% LMSNOTCH  Adaptive mains canceller with sine/cosine references.
%   f0 : scalar (fixed reference frequency) or vector (instantaneous frequency per sample,
%        e.g. from trackMains). mode 'lms' (default) or 'nlms'.
if nargin < 5, mode = 'lms'; end
x = x(:); n = numel(x);
if isscalar(f0), ph = 2*pi*f0*(0:n-1)'/fs; else, ph = 2*pi*cumsum(f0(:))/fs; end
R = [sin(ph) cos(ph)];
[e, W] = adaptiveCancel(x, R, mode, mu);
end
