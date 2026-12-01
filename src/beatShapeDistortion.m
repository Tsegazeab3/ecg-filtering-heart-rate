function d = beatShapeDistortion(x, y, ref, fs)
% BEATSHAPEDISTORTION  Median per-beat PRD (%) between x and y, each beat window [-0.25, +0.40] s around R
%   after removing a straight line from both. Slow baseline wander in the record therefore does not count
%   as distortion; QRS, ST and T shape changes do.
x = x(:); y = y(:); n = numel(x); a = round(0.25*fs); b = round(0.40*fs); t = (0:a+b)' ; V = [ones(size(t)) t];
v = zeros(0,1);
for k = 1:numel(ref)
    r = ref(k); if r - a < 1 || r + b > n, continue; end
    xw = x(r-a:r+b); yw = y(r-a:r+b);
    xw = xw - V * (V \ xw); yw = yw - V * (V \ yw);
    v(end+1,1) = 100 * norm(yw - xw) / max(norm(xw), eps); %#ok<AGROW>
end
if isempty(v), d = NaN; else, d = median(v); end
end
