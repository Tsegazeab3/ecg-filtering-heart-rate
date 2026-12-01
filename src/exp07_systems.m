function exp07_systems(D, cfg)
% EXP07  Implementation study: streaming, latency, runtime, sampling rate, quantisation, ablation, causal vs offline.
fs = D.fs; say('\n=== Exp 7: systems and robustness study ===\n'); rec = D.rec(1); n = numel(rec.x);
o = struct('hpFc', cfg.hpFc, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc, 'causal', false);
sos = ecgChainSOS(fs, o); xn = makeNoisy(rec, 'em', 12, fs, cfg.mainsF);
% ---- 7A streaming equivalence and compute cost
blk = 64; zi = zeros(2, size(sos,1)); ys = zeros(n,1); tb = zeros(ceil(n/blk),1);
for k = 1:ceil(n/blk)
    i = (k-1)*blk + 1; j = min(n, k*blk); t0 = tic; [ys(i:j), zi] = sosApply(sos, xn(i:j), zi); tb(k) = toc(t0);
end
yb = sosApply(sos, xn); dmax = max(abs(ys - yb));
[bc, ac] = sos2tf(sos); [gd, fq] = grpdelay(bc, ac, 4096, fs); gdms = interp1(fq, gd, 10) / fs * 1000;
[~, info] = panTompkins(sosApply(sos, xn), fs, true); m = zeros(0,1);
for k = 1:numel(info.mwiPeaks), [d, j] = min(abs(rec.ref - info.mwiPeaks(k))); if d < 0.4*fs, m(end+1,1) = info.mwiPeaks(k) - rec.ref(j); end, end %#ok<AGROW>
lat = median(m) / fs * 1000;
say('  streaming (%d-sample blocks) equals batch filtering: max difference %.1e; chain group delay at 10 Hz %.1f ms\n', blk, dmax, gdms);
say('  causal detector decision latency (integrator peak after the R wave): %.0f ms; filter compute %.2f us/sample\n', lat, mean(tb)/blk*1e6);
% ---- 7B runtime per second of signal
meths = {'simple','pt','wavelet'}; rt = zeros(1, 3);
for mi = 1:3
    tt = zeros(3,1); for rep = 1:3, t0 = tic; runDetector(meths{mi}, xn, fs, o); tt(rep) = toc(t0); end
    rt(mi) = median(tt) / (n/fs);
end
writeTable(fullfile(cfg.outDir, 'tab16_runtime.csv'), {'method','seconds_per_second_of_ECG'}, [meths(:) num2cell(rt(:))]);
say('  runtime per second of ECG (chain + detector): simple %.3f ms, PT %.3f ms, wavelet %.3f ms\n', rt*1000);
% ---- 7C sampling-rate study (mean over the first nS records, em noise at 12 dB)
nS = min(6, numel(D.rec)); rows = {}; fsList = [360 250 125 100];
for f2 = fsList
    acc = zeros(nS, 5);
    for r = 1:nS
        xr = makeNoisy(D.rec(r), 'em', 12, fs, cfg.mainsF); refr = D.rec(r).ref;
        if f2 == fs, x2 = xr; ref2 = refr; else
            [p, q] = rat(f2/fs); x2 = resample(xr, p, q); ref2 = round((refr - 1) * f2 / fs) + 1;
        end
        o2 = o; if cfg.lpFc >= 0.45*f2, o2.lpFc = floor(0.4*f2); end
        pk = runDetector('pt', x2, f2, o2); e = evalPeaks(pk, ref2, f2, cfg.tolSec);
        acc(r, :) = [e.Se e.PPV e.F1 e.jitterMs(1) e.jitterMs(2)];
    end
    mm = zeros(1, 5); for cc = 1:5, mm(cc) = meanOmitNaN(acc(:, cc)); end
    rows(end+1, :) = {f2, mm(1), mm(2), mm(3), mm(4), mm(5)}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab17_sampling_rate.csv'), {'fs_Hz','Se','PPV','F1','jitter_mean_ms','jitter_std_ms'}, rows);
say('  sampling rate (mean of %d records): F1 = %s at fs = %s Hz\n', nS, mat2str(cell2mat(rows(:,4))', 3), mat2str(fsList));
% ---- 7D quantisation: input samples and filter coefficients (mean over the same nS records)
rows = {}; ref = rec.ref;
for b = [16 12 10 8]
    f = zeros(nS, 1);
    for r = 1:nS
        xr = makeNoisy(D.rec(r), 'em', 12, fs, cfg.mainsF);
        pk = runDetector('pt', quantiseSignal(xr, b), fs, o); f(r) = evalPeaks(pk, D.rec(r).ref, fs, cfg.tolSec).F1;
    end
    rows(end+1, :) = {'input samples', b, 1, mean(f)}; %#ok<AGROW>
end
for b = [18 16 14 12 10 8]
    [sq, st] = quantiseSOS(sos, b); f = zeros(nS, 1);
    if st
        for r = 1:nS
            xr = makeNoisy(D.rec(r), 'em', 12, fs, cfg.mainsF); y = sosFiltFilt(sq, xr);
            if all(isfinite(y)), pk = panTompkins(y, fs, false); f(r) = evalPeaks(pk, D.rec(r).ref, fs, cfg.tolSec).F1; end
        end
    end
    rows(end+1, :) = {'filter coefficients', b, st, mean(f)}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab18_quantisation.csv'), {'what_is_quantised','bits','filters_stable','F1'}, rows);
say('  quantisation F1 (coefficients, 18..8 bit): %s (0 = unstable filter)\n', mat2str(cell2mat(rows(5:end,4))', 3));
fig = newFig(cfg, 900, 400); isC = strcmp(rows(:,1), 'filter coefficients');
plot(cell2mat(rows(~isC,2)), cell2mat(rows(~isC,4)), 'o-', cell2mat(rows(isC,2)), cell2mat(rows(isC,4)), 's-'); grid on; legend('input samples', 'filter coefficients', 'Location', 'southeast');
xlabel('Word length (bits)'); ylabel('F1'); title('Fixed-point effects (direct-form biquads with a 0.5 Hz high-pass are very coefficient-sensitive)'); ylim([0 1.05]);
saveFig(fig, cfg.outDir, 'fig18_quantisation');
% ---- 7E ablation under combined noise (bw 18 dB + ma 18 dB + mains 18 dB)
nR = min(6, numel(D.rec)); variants = {'full chain', 'no high-pass', 'no notch', 'no low-pass', 'no cleaning'}; f1 = zeros(nR, numel(variants));
for r = 1:nR
    rc = D.rec(r); xx = addNoiseSNR(rc.x, rc.nz.bw, 18); xx = addNoiseSNR(xx, rc.nz.ma, 18); xx = xx + makeMains(numel(xx), fs, cfg.mainsF, 1, 0.3, 20) * sqrt(var(rc.x)/(0.5*10^1.8));
    for v = 1:numel(variants)
        ov = o;
        switch v, case 2, ov.hpFc = []; case 3, ov.notchF = []; case 4, ov.lpFc = []; case 5, ov.hpFc = []; ov.notchF = []; ov.lpFc = []; end
        pk = runDetector('pt', xx, fs, ov); f1(r, v) = evalPeaks(pk, rc.ref, fs, cfg.tolSec).F1;
    end
end
writeTable(fullfile(cfg.outDir, 'tab19_ablation.csv'), {'variant','mean_F1','F1_ci_low','F1_ci_high'}, [variants(:) num2cell(mean(f1)') ...
    num2cell(cell2mat(arrayfun(@(v) bootstrapCI(f1(:,v), cfg.nBoot, 0.05, cfg.seed), 1:numel(variants), 'UniformOutput', false)'))]);
say('  ablation mean F1: %s\n', strjoin(cellfun(@(a, b) sprintf('%s %.3f', a, b), variants, num2cell(mean(f1)), 'UniformOutput', false), ' | '));
fig = newFig(cfg, 800, 420); bar(mean(f1)); set(gca, 'XTickLabel', variants); ylim([0 1.05]); grid on; ylabel('mean F1'); title('Ablation: contribution of each stage (bw + muscle + mains noise)');
saveFig(fig, cfg.outDir, 'fig19_ablation');
% ---- 7F causal vs offline detection
rows = {}; oc = o; oc.causal = true;
for k = 1:2
    oo = o; if k == 2, oo = oc; end
    f = zeros(nR,1); j = zeros(nR,1);
    for r = 1:nR
        xx = makeNoisy(D.rec(r), 'em', 12, fs, cfg.mainsF); pk = runDetector('pt', xx, fs, oo); e = evalPeaks(pk, D.rec(r).ref, fs, cfg.tolSec); f(r) = e.F1; j(r) = e.jitterMs(1);
    end
    nmk = {'zero-phase offline', 'causal streaming'}; rows(end+1, :) = {nmk{k}, mean(f), mean(j)}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab20_causal_vs_offline_detection.csv'), {'mode','mean_F1','mean_location_offset_ms'}, rows);
say('  causal vs offline PT (em 12 dB): F1 %.3f vs %.3f, R-location offset %.1f ms vs %.1f ms\n', rows{2,2}, rows{1,2}, rows{2,3}, rows{1,3});
end
