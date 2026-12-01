function P = lombScargle(t, y, f)
% LOMBSCARGLE  Lomb-Scargle periodogram of unevenly sampled data (t in s, f in Hz).
t = t(:); y = y(:) - mean(y); P = zeros(numel(f), 1); v = var(y);
for i = 1:numel(f)
    w = 2*pi*f(i);
    tau = atan2(sum(sin(2*w*t)), sum(cos(2*w*t))) / (2*w);
    c = cos(w*(t - tau)); s = sin(w*(t - tau));
    P(i) = 0.5 * ((sum(y.*c))^2 / sum(c.^2) + (sum(y.*s))^2 / sum(s.^2)) / max(v, eps);
end
end
