function exp01_noiseAnalysis(D, cfg)
% EXP01  Characterise signal and noise spectra from the data itself (justifies every filter spec).
fs = D.fs; rec = D.rec(1); x = rec.x; n = numel(x);
say('\n=== Exp 1: noise characterisation (record %s, source: %s) ===\n', rec.name, D.source);
% --- PSD with labelled bands
[P, f] = psdWelch(x, fs, 4096, 2048, 4096);
fig = newFig(cfg, 1000, 520);
semilogy(f, P, 'k', 'LineWidth', 1); hold on; xlim([0 100]); grid on;
yl = ylim; bands = {[0 0.5], 'baseline wander', [0.9 0.9 1]; [5 25], 'QRS energy', [0.9 1 0.9]; [40 100], 'muscle / HF noise', [1 0.9 0.9]};
for b = 1:size(bands, 1)
    patch([bands{b,1}(1) bands{b,1}(2) bands{b,1}(2) bands{b,1}(1)], [yl(1) yl(1) yl(2) yl(2)], bands{b,3}, 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    text(mean(bands{b,1}), yl(2)/3, bands{b,2}, 'Rotation', 90, 'FontSize', 9);
end
semilogy(f, P, 'k', 'LineWidth', 1);
xlabel('Frequency (Hz)'); ylabel('PSD (mV^2/Hz)'); title(sprintf('Raw ECG spectrum, record %s', rec.name));
saveFig(fig, cfg.outDir, 'fig01_psd_bands');
% --- spectrogram (own STFT so it works everywhere)
nw = 2*fs; hop = fs; nf = floor((n - nw)/hop) + 1; S = zeros(nw/2+1, nf);
w = 0.5 - 0.5*cos(2*pi*(0:nw-1)'/nw);
for k = 1:nf
    X = fft((x((k-1)*hop + (1:nw)) - mean(x((k-1)*hop + (1:nw)))) .* w); S(:, k) = abs(X(1:nw/2+1)).^2;
end
fa = (0:nw/2)' * fs / nw; m = fa <= 100;
fig = newFig(cfg, 1000, 450);
imagesc(((0:nf-1)*hop + nw/2)/fs, fa(m), 10*log10(S(m,:) + eps)); axis xy; colorbar;
xlabel('Time (s)'); ylabel('Frequency (Hz)'); title('Spectrogram (is the noise stationary?)');
saveFig(fig, cfg.outDir, 'fig02_spectrogram');
% --- numeric noise table: band powers of each record plus each noise type
rows = {};
for i = 1:numel(D.rec)
    [Pi, fi] = psdWelch(D.rec(i).x, fs, 4096, 2048, 4096);
    tot = bandPower(Pi, fi, 0, fs/2);
    [f50, prom] = estimateMains(D.rec(i).x, fs, [45 65]); if prom < 10, f50 = NaN; end
    rows(end+1, :) = {D.rec(i).name, 100*bandPower(Pi, fi, 0, 0.5)/tot, 100*bandPower(Pi, fi, 5, 25)/tot, ...
        100*bandPower(Pi, fi, 40, fs/2)/tot, f50}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab01_record_spectra.csv'), {'record','pct_power_below_0p5Hz','pct_power_5_25Hz','pct_power_above_40Hz','mains_line_Hz_45_65_NaN_if_none'}, rows);
if isnan(rows{1,5}), say('  no distinct 45-65 Hz line in record %s\n', rows{1,1}); else, say('  mains line found at %.2f Hz in record %s (MIT-BIH was recorded in a 60 Hz country)\n', rows{1,5}, rows{1,1}); end
% --- noise types at 12 dB: what each one looks like in the spectrum
fig = newFig(cfg, 1000, 520); cols = {'b','r','m','g'}; k = 0;
for t = cfg.noiseTypes
    k = k + 1; xn = makeNoisy(rec, t{1}, 12, fs, cfg.mainsF);
    [Pn, fn] = psdWelch(xn - x, fs, 4096, 2048, 4096);
    semilogy(fn, Pn, cols{k}, 'LineWidth', 1.2); hold on;
end
legend(cfg.noiseTypes, 'Location', 'northeast'); grid on; xlim([0 100]);
xlabel('Frequency (Hz)'); ylabel('PSD of added noise (mV^2/Hz)'); title('Spectra of the injected noise types (12 dB SNR)');
saveFig(fig, cfg.outDir, 'fig03_noise_spectra');
end
