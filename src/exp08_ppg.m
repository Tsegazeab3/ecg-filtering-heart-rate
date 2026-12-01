function exp08_ppg(D, cfg)
% EXP08  Optional PPG extension: pulse-peak detection and BPM compared with the ECG-derived rate.
%   Uses BIDMC (PhysioNet) if downloadable, else a synthetic PPG built from the ECG beat times.
say('\n=== Exp 8: PPG extension ===\n'); fsP = 125; src = 'synthetic'; ppg = []; ecg = [];
if cfg.runPPG && ~cfg.useSynthetic
    try
        d = fullfile(cfg.dataDir, 'bidmc'); f = fullfile(d, 'bidmc_01_Signals.csv');
        if ~exist(f, 'file'), websave(f, 'https://physionet.org/files/bidmc/1.0.0/bidmc_csv/bidmc_01_Signals.csv'); end
        fid = fopen(f); h = strtrim(strsplit(fgetl(fid), ',')); fclose(fid);
        M = dlmread(f, ',', 1, 0); ip = find(strcmp(h, 'PLETH'), 1); ie = find(strcmp(h, 'II'), 1);
        if ~isempty(ip) && ~isempty(ie), ppg = M(:, ip); ecg = M(:, ie); src = 'BIDMC bidmc01'; end
    catch
    end
end
if isempty(ppg)
    [x, ref] = ecgSynth(fsP, 240, 74, 7); seedRNG(7); t = (0:numel(x)-1)'/fsP; ppg = zeros(size(x)); ecg = x;
    for k = 1:numel(ref)
        tc = ref(k)/fsP + 0.22; ppg = ppg + exp(-(t - tc).^2/(2*0.07^2)) + 0.35*exp(-(t - tc - 0.28).^2/(2*0.09^2));
    end
    ppg = ppg + 0.3*sin(2*pi*0.2*t) + 0.05*randn(size(t));
end
n = numel(ppg); sos = butterSOS(2, [0.5 8], fsP, 'bandpass'); z = sosFiltFilt(sos, ppg);
thr = 0.3 * percentileLite(z, 95); pk = findPeaksLite(z, round(0.3*fsP), thr);
oe = struct('hpFc', 0.5, 'notchF', [], 'notchQ', 30, 'lpFc', 40); pe = runDetector('pt', ecg(:), fsP, oe);
bp = bpmWindows(pk, n, fsP, 10); be = bpmWindows(pe, n, fsP, 10); ok = ~isnan(bp) & ~isnan(be); e = bp(ok) - be(ok);
say('  source: %s | PPG pulses %d, ECG beats %d | BPM MAE %.2f, bias %+.2f BPM over %d windows\n', src, numel(pk), numel(pe), mean(abs(e)), mean(e), numel(e));
fig = newFig(cfg, 1000, 420); a = 1; b = min(n, 15*fsP); tt = (a:b)'/fsP;
plot(tt, z(a:b), 'b'); hold on; q = pk(pk <= b); plot(q/fsP, z(q), 'ro', 'MarkerFaceColor', 'r'); grid on; xlabel('Time (s)'); ylabel('a.u.'); title(sprintf('PPG pulse peaks (%s)', src));
saveFig(fig, cfg.outDir, 'fig20_ppg_peaks');
writeTable(fullfile(cfg.outDir, 'tab21_ppg_vs_ecg_bpm.csv'), {'source','MAE_BPM','bias_BPM','windows'}, {src, mean(abs(e)), mean(e), numel(e)});
end
