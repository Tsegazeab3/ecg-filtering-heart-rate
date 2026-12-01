function p = bandPower(P, f, lo, hi)
% BANDPOWER  Integrate a PSD between lo and hi (Hz).
m = f >= lo & f <= hi;
p = trapz(f(m), P(m));
end
