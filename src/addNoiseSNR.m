function y = addNoiseSNR(x, nz, snr_dB)
% ADDNOISESNR  y = x + k*nz with k chosen so that var(x)/var(k*nz) = snr_dB.
x = x(:); nz = nz(:); nz = nz - mean(nz);
k = sqrt(var(x) / (var(nz) * 10^(snr_dB/10)));
y = x + k * nz;
end
