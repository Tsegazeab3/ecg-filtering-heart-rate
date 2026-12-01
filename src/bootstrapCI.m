function ci = bootstrapCI(v, B, alpha, seed)
% BOOTSTRAPCI  Percentile bootstrap confidence interval of the mean (no toolbox).
v = v(~isnan(v(:))); v = v(:);
if isempty(v), ci = [NaN NaN]; return; end
if nargin < 4, seed = 1; end
seedRNG(seed); n = numel(v); m = zeros(B, 1);
for b = 1:B, m(b) = mean(v(randi(n, n, 1))); end
m = sort(m); ci = [m(max(1, floor(B*alpha/2))), m(min(B, ceil(B*(1-alpha/2))))];
end
