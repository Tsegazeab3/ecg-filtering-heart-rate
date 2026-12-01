function sos = butterSOS(order, fc, fs, type)
% BUTTERSOS  Butterworth design returned as biquads with the gain folded into the first section.
%   fc is scalar for 'low'/'high' or [lo hi] for 'bandpass'.
[z, p, k] = butter(order, fc/(fs/2), type);
[sos, g] = zp2sos(z, p, k);
sos(1, 1:3) = sos(1, 1:3) * g;
end
