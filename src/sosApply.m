function [y, zf] = sosApply(sos, x, zi)
% SOSAPPLY  Causal filtering through a cascade of biquads, with optional state in/out.
%   zi/zf are 2 x nsec state matrices (use zeros(2,size(sos,1)) to start).
x = x(:); ns = size(sos, 1);
if nargin < 3 || isempty(zi), zi = zeros(2, ns); end
zf = zeros(2, ns); y = x;
for s = 1:ns
    b = sos(s, 1:3) / sos(s, 4); a = sos(s, 4:6) / sos(s, 4);
    [y, zf(:, s)] = filter(b, a, y, zi(:, s));
end
end
