function y = starletDenoise(x, J, rule)
% STARLETDENOISE  Undecimated (a trous, B3-spline) wavelet denoising with level-wise MAD thresholds.
%   rule: 'soft' or 'hard'. Reconstruction is exact: x = c_J + sum(w_j). No toolbox needed.
x = x(:); c = x; wj = cell(J, 1); h = [1 4 6 4 1] / 16;
for j = 1:J
    hk = zeros(1, (numel(h)-1)*2^(j-1) + 1); hk(1:2^(j-1):end) = h;
    pad = (numel(hk) - 1) / 2;
    cp = [c(pad+1:-1:2); c; c(end-1:-1:end-pad)];
    cn = conv(cp, hk(:), 'valid');
    wj{j} = c - cn; c = cn;
end
y = c;
for j = 1:J
    s = median(abs(wj{j})) / 0.6745;                  % robust noise level at this scale
    T = s * sqrt(2 * log(numel(x)));
    w = wj{j};
    if strcmp(rule, 'soft'), w = sign(w) .* max(abs(w) - T, 0); else, w(abs(w) < T) = 0; end
    y = y + w;
end
end
