function exp02_filterDesign(D, cfg)
% EXP02  Filter design: specs and frequency responses, baseline/notch trade-offs, adaptive notch, causal vs zero-phase.
fs = D.fs; nrec = min(3, numel(D.rec));
say('\n=== Exp 2: filter design and comparison ===\n');
% ---------- 2A frequency responses and specification table
fcHP = cfg.hpFc;
[b1,a1] = designBaseline('butter', fcHP, fs); [b2,a2] = designBaseline('ellip', fcHP, fs); [b3,a3] = designBaseline('fir', fcHP, fs);
[bn30,an30] = notchCoef(cfg.mainsF, fs, 30); [bn10,an10] = notchCoef(cfg.mainsF, fs, 10); [bn50,an50] = notchCoef(cfg.mainsF, fs, 50);
[blp,alp] = sos2tf(butterSOS(4, cfg.lpFc, fs, 'low'));
filt = {'HP Butterworth o2',b1,a1; 'HP Elliptic o2',b2,a2; 'HP FIR Kaiser',b3,a3; 'Notch Q=10',bn10,an10; 'Notch Q=30',bn30,an30; 'Notch Q=50',bn50,an50; 'LP Butterworth o4',blp,alp};
rows = cell(size(filt,1), 10);
for i = 1:size(filt, 1)
    [b, a] = deal(filt{i,2}, filt{i,3}); [H, fq] = freqz(b, a, 16384, fs); mag = 20*log10(abs(H) + 1e-12);
    g = @(f0) interp1(fq, mag, f0);
    gd = grpdelay(b, a, 16384, fs); gd10 = interp1(fq, gd, 10) / fs * 1000;
    order = max(numel(b), numel(a)) - 1;
    pb = fq >= 5 & fq <= 30; rip = max(mag(pb)) - min(mag(pb));
    bwid = NaN;
    if ~isempty(strfind(filt{i,1}, 'Notch'))
        lo = fq(fq < cfg.mainsF & mag > -3); hi = fq(fq > cfg.mainsF & mag > -3); bwid = min(hi) - max(lo);
    end
    rows(i, :) = {filt{i,1}, order, g(0.05), g(0.5), g(10), g(40), g(cfg.mainsF), bwid, gd10, rip};
end
writeTable(fullfile(cfg.outDir, 'tab02_filter_specs.csv'), {'filter','order','gain_dB_0.05Hz','gain_dB_0.5Hz','gain_dB_10Hz','gain_dB_40Hz','gain_dB_mains','notch_3dB_bandwidth_Hz','group_delay_ms_10Hz','ripple_dB_5to30Hz'}, rows);
fig = newFig(cfg, 1100, 800);
subplot(2,2,1); hold on; cl = {'b','r','k'};
for i = 1:3, [H, fq] = freqz(filt{i,2}, filt{i,3}, 8192, fs); plot(fq, 20*log10(abs(H)+1e-9), cl{i}, 'LineWidth', 1.2); end
xlim([0 3]); ylim([-60 5]); grid on; legend('Butterworth','Elliptic','FIR Kaiser','Location','southeast'); title('Baseline high-pass: magnitude'); xlabel('Hz'); ylabel('dB');
subplot(2,2,2); hold on;
for i = 1:2, [gdv, fq] = grpdelay(filt{i,2}, filt{i,3}, 8192, fs); plot(fq, gdv/fs*1000, cl{i}, 'LineWidth', 1.2); end
xlim([0 40]); ylim([0 20]); grid on; legend('Butterworth','Elliptic'); title('IIR high-pass group delay (FIR Kaiser: constant 2000 ms)'); xlabel('Hz'); ylabel('ms');
subplot(2,2,3); hold on; cq = {'b','r','k'};
for i = 4:6, [H, fq] = freqz(filt{i,2}, filt{i,3}, 8192, fs); plot(fq, 20*log10(abs(H)+1e-9), cq{i-3}, 'LineWidth', 1.2); end
xlim([40 60]); ylim([-50 3]); grid on; legend('Q=10','Q=30','Q=50','Location','south'); title('Mains notch: magnitude'); xlabel('Hz'); ylabel('dB');
subplot(2,2,4); sos = ecgChainSOS(fs, struct('hpFc', fcHP, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc)); [bc, ac] = sos2tf(sos);
[H, fq] = freqz(bc, ac, 8192, fs); plot(fq, 20*log10(abs(H)+1e-9), 'k', 'LineWidth', 1.2); xlim([0 80]); ylim([-60 5]); grid on; title('Display chain HP + notch + LP'); xlabel('Hz'); ylabel('dB');
saveFig(fig, cfg.outDir, 'fig04_frequency_responses');
fig = newFig(cfg, 700, 600); zplane(bc, ac); title('Pole-zero plot of the display chain'); saveFig(fig, cfg.outDir, 'fig05_polezero');
% ---------- 2B baseline-wander cut-off sweep: noise removal versus distortion of the clean record
%   noise SNR improvement = ||xn - x||^2 / ||M(xn) - M(x)||^2 ; distortion = what M does to the untouched record
fcList = [0.05 0.1 0.25 0.5 1 2]; res = zeros(numel(fcList)+1, 3);
for i = 1:nrec
    rec = D.rec(i); x = rec.x; xn = makeNoisy(rec, 'bw', 12, fs, cfg.mainsF); ein = xn - x; ein = ein - mean(ein); xm = x - mean(x);
    for j = 1:numel(fcList)+1
        if j <= numel(fcList), so = butterSOS(2, fcList(j), fs, 'high'); y1 = sosFiltFilt(so, xn); y0 = sosFiltFilt(so, x);
        else, y1 = medianBaselineRemove(xn, fs); y0 = medianBaselineRemove(x, fs); end
        eo = y1 - y0; eo = eo - mean(eo); md = distortionMetrics(x, x, y0, rec.ref, fs);
        res(j,:) = res(j,:) + [10*log10(sum(ein.^2)/max(sum(eo.^2), eps)), beatShapeDistortion(x, y0, rec.ref, fs), md.STshift_mV] / nrec;
    end
end
rows = [num2cell(fcList(:)) num2cell(res(1:end-1,:))]; rows(end+1,:) = {'median-baseline', res(end,1), res(end,2), res(end,3)};
rows(:,1) = cellfun(@(v) num2str(v), rows(:,1), 'UniformOutput', false);
writeTable(fullfile(cfg.outDir, 'tab03_baseline_cutoff_sweep.csv'), {'cutoff_Hz','noise_SNR_improvement_dB','beat_shape_distortion_of_clean_pct','ST_shift_of_clean_mV'}, rows);
fig = newFig(cfg, 1000, 420);
subplot(1,3,1); semilogx(fcList, res(1:end-1,1), 'o-'); grid on; xlabel('HP cut-off (Hz)'); ylabel('dB'); title('Wander removal (SNR improvement)');
subplot(1,3,2); semilogx(fcList, res(1:end-1,2), 'o-'); grid on; xlabel('HP cut-off (Hz)'); ylabel('beat PRD (%)'); title('Beat-shape distortion');
subplot(1,3,3); semilogx(fcList, res(1:end-1,3)*1000, 'o-'); grid on; xlabel('HP cut-off (Hz)'); ylabel('\muV'); title('ST-segment shift of clean ECG');
saveFig(fig, cfg.outDir, 'fig06_baseline_cutoff_sweep');
say('  baseline sweep (beat-shape distortion): %.1f%% at %.2f Hz, %.1f%% at %.2f Hz, %.1f%% at %.2f Hz; wander removal %.1f dB at %.2f Hz vs %.1f dB at %.2f Hz\n', res(1,2), fcList(1), res(4,2), fcList(4), res(6,2), fcList(6), res(1,1), fcList(1), res(4,1), fcList(4));
% ---------- 2C mains mismatch: fixed notch vs adaptive notch (tracked frequency)
rec = D.rec(1); x = rec.x; n = numel(x); [~, f] = psdWelch(x, fs, 4096, 2048); f0 = cfg.mainsF;
offs = [0 0.25 0.5]; names = {'none','fixed notch Q=30','fixed notch Q=10','LMS at nominal f0','LMS tracked f0'}; resid = zeros(numel(offs)+1, numel(names));
cases = [offs(:)'; zeros(1, numel(offs))]; labels = cell(1, numel(offs)+1);
for c = 1:numel(offs)+1
    if c <= numel(offs), mn = makeMains(n, fs, f0 + offs(c), 0.3, 0, 20); labels{c} = sprintf('constant +%.2f Hz', offs(c));
    else, mn = makeMains(n, fs, f0, 0.3, 0.5, 20); labels{c} = sprintf('drift %g +/- 0.5 Hz', f0); end
    xn = x + mn; band = [f0-2 f0+2];
    ys = {xn, filter(bn30, an30, xn), filter(bn10, an10, xn), lmsNotch(xn, f0, fs, 0.02), lmsNotch(xn, trackMains(xn, fs, f0, 2), fs, 0.02)};
    for k = 1:5
        P = psdWelch(ys{k}, fs, 4096, 2048); resid(c, k) = 10*log10(bandPower(P, f, band(1), band(2)) / bandPower(psdWelch(xn, fs, 4096, 2048), f, band(1), band(2)));
    end
end
rows = [labels(:) num2cell(resid)];
writeTable(fullfile(cfg.outDir, 'tab04_mains_mismatch.csv'), ['case' strrep(names, ',', '')], rows);
fig = newFig(cfg, 900, 450); bar(resid(:, 2:5)); set(gca, 'XTickLabel', labels); legend(names(2:5), 'Location', 'southoutside'); ylabel('Residual mains power vs input (dB)'); grid on; title('Mains interference left after each method (lower is better)');
saveFig(fig, cfg.outDir, 'fig07_mains_mismatch');
say('  drifting mains: residual %.1f dB (fixed Q=30), %.1f dB (Q=10), %.1f dB (tracked LMS)\n', resid(end,2), resid(end,3), resid(end,5));
% ---------- 2D causal vs zero-phase
rows = {}; so = ecgChainSOS(fs, struct('hpFc', fcHP, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc));
rec = D.rec(1); x = rec.x; zp = sosFiltFilt(so, x); ca = sosApply(so, x);
for k = 1:2
    if k == 1, y = zp; nm = 'zero-phase (filtfilt style)'; else, y = ca; nm = 'causal (filter)'; end
    dl = qrsDelay(x, y, rec.ref, fs); ya = y; if k == 2, sh = round(dl/1000*fs); ya = [y(sh+1:end); zeros(sh,1)]; end
    if k == 1, m = struct('RampErrPct', 0, 'PRD', 0, 'STshift_mV', 0); else, m = distortionMetrics(zp, zp, ya, rec.ref, fs); end   % causal measured against the zero-phase output
    rows(end+1,:) = {nm, dl, m.RampErrPct, m.PRD, m.STshift_mV*1000}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab05_causal_vs_zerophase.csv'), {'mode','R_peak_delay_ms','R_amplitude_diff_vs_zerophase_pct','PRD_vs_zerophase_pct_after_delay_compensation','ST_shift_vs_zerophase_uV'}, rows);
fig = newFig(cfg, 1000, 420); a = round(10*fs); b = a + round(6*fs); t = (a:b)'/fs;
plot(t, x(a:b), 'Color', [.6 .6 .6], 'LineWidth', 1); hold on; plot(t, zp(a:b), 'b', 'LineWidth', 1.1); plot(t, ca(a:b), 'r', 'LineWidth', 1.1);
legend('original', 'zero-phase', 'causal'); xlabel('Time (s)'); ylabel('mV'); grid on; title('Causal filtering delays and reshapes the QRS; zero-phase does not');
saveFig(fig, cfg.outDir, 'fig08_causal_vs_zerophase');
say('  causal chain delays the R wave by %.1f ms; zero-phase by %.1f ms\n', rows{2,2}, rows{1,2});
% ---------- raw vs filtered figure with the real beats
% Uses an UNTOUCHED record (no injected noise): record 101 has strong real baseline wander, and the real 60 Hz line is present.
ri = 1; for i = 1:numel(D.rec), if strcmp(D.rec(i).name, '101'), ri = i; end, end
rec = D.rec(ri); xn = rec.x; xc = sosFiltFilt(so, xn); a = round(5*fs); b = a + round(8*fs); t = (a:b)'/fs;
fig = newFig(cfg, 1000, 480);
subplot(2,1,1); plot(t, xn(a:b), 'k'); grid on; ylabel('mV'); title(sprintf('Original record %s, untouched (real baseline wander and real %g Hz hum)', rec.name, cfg.mainsF));
subplot(2,1,2); plot(t, xc(a:b), 'b'); grid on; ylabel('mV'); xlabel('Time (s)'); title('After HP 0.5 Hz + notch + LP 40 Hz (zero-phase)');
saveFig(fig, cfg.outDir, 'fig09_raw_vs_filtered');
[P1, f1] = psdWelch(xn, fs, 4096, 2048); [P2, f2] = psdWelch(xc, fs, 4096, 2048);
fig = newFig(cfg, 1000, 450); semilogy(f1, P1, 'r', f2, P2, 'b', 'LineWidth', 1.1); xlim([0 100]); grid on; legend('before','after'); xlabel('Hz'); ylabel('PSD (mV^2/Hz)'); title(sprintf('Record %s before and after filtering (no injected noise)', rec.name));
saveFig(fig, cfg.outDir, 'fig10_psd_before_after');
end
