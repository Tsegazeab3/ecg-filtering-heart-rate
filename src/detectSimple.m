function loc = detectSimple(xc, fs)
% DETECTSIMPLE  Baseline detector: band-pass 5-15 Hz, rectify, amplitude threshold + refractory period.
sos = butterSOS(2, [5 15], fs, 'bandpass');
z = abs(sosFiltFilt(sos, xc));
thr = 0.4 * percentileLite(z, 99.5);                       % amplitude threshold from the data itself
loc = findPeaksLite(z, round(0.25*fs), thr);
end
