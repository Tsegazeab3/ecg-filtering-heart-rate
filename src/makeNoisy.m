function xn = makeNoisy(rec, type, snr, fs, f0)
% MAKENOISY  Add one noise type to a record at a target SNR. 'pl' = drifting power-line (at cfg.mainsF) interference.
x = rec.x;
if strcmp(type, 'pl')
    nz = makeMains(numel(x), fs, f0, 1, 0.3, 20);
else
    nz = rec.nz.(type);
end
xn = addNoiseSNR(x, nz, snr);
end
