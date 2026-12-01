function q = percentileLite(v, p)
% PERCENTILELITE  p-th percentile (0-100) with linear interpolation; no Statistics Toolbox needed.
v = sort(v(~isnan(v(:)))); n = numel(v);
if n == 0, q = NaN; return; end
pos = 1 + (n - 1) * p / 100; lo = floor(pos); hi = ceil(pos);
q = v(lo) + (pos - lo) * (v(hi) - v(lo));
end
