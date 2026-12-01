function p = wilcoxonSignedRank(a, b)
% WILCOXONSIGNEDRANK  Two-sided paired Wilcoxon signed-rank p-value (exact for n<=25, else normal approx.).
d = a(:) - b(:); d = d(d ~= 0 & ~isnan(d)); n = numel(d);
if n == 0, p = 1; return; end
[~, o] = sort(abs(d)); r = zeros(n, 1); sd = abs(d(o)); i = 1;
while i <= n                                     % average ranks for ties
    j = i; while j < n && sd(j+1) == sd(i), j = j + 1; end
    r(o(i:j)) = (i + j) / 2; i = j + 1;
end
Wp = sum(r(d > 0));
if n <= 25
    r2 = round(2*r); tot = sum(r2); cnt = zeros(1, tot+1); cnt(1) = 1;    % DP over doubled ranks
    for k = 1:n
        cnt(r2(k)+1:end) = cnt(r2(k)+1:end) + cnt(1:end-r2(k));
    end
    cnt = cnt / sum(cnt); w2 = round(2*Wp);
    pl = sum(cnt(1:w2+1)); pu = sum(cnt(w2+1:end));
    p = min(1, 2 * min(pl, pu));
else
    mu = n*(n+1)/4; sg = sqrt(n*(n+1)*(2*n+1)/24);
    z = (Wp - mu) / sg; p = erfc(abs(z) / sqrt(2));
end
end
