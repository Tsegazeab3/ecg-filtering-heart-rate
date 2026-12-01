function [sq, stable] = quantiseSOS(sos, bits)
% QUANTISESOS  Quantise biquad coefficients to signed fixed point with bits-2 fractional bits (range [-2,2)).
%   b coefficients are quantised per section after normalising by a power-of-two scale (kept exact),
%   a-coefficients (all in (-2,2)) are quantised directly. stable = all poles inside the unit circle.
sq = sos; fr = bits - 2; lsb = 2^(-fr);
qf = @(c) min(max(round(c / lsb) * lsb, -2), 2 - lsb);
stable = true;
for s = 1:size(sos, 1)
    bb = sos(s, 1:3) / sos(s, 4); aa = sos(s, 4:6) / sos(s, 4);
    sc = 2^ceil(log2(max(abs(bb)) + eps)); if sc < 1, sc = 1; end
    bq = qf(bb / sc) * sc; aq = [1 qf(aa(2)) qf(aa(3))];
    sq(s, :) = [bq aq];
    if max(abs(roots(aq))) >= 1, stable = false; end
end
end
