function R = exp04_detectors(D, cfg)
% EXP04  Detector comparison across records, noise types and SNRs, with statistics.
%   Methods: simple threshold, Pan-Tompkins (zero-phase), wavelet, Pan-Tompkins causal.
fs = D.fs; say('\n=== Exp 4: R-peak detection comparison ===\n');
methods = {'simple', 'pt', 'wavelet', 'pt-causal'}; nM = numel(methods);
types = cfg.noiseTypes; snrs = cfg.snrList; nR = numel(D.rec);
o = struct('hpFc', cfg.hpFc, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc, 'causal', false);
oc = o; oc.causal = true;
res = []; % rows: rec type snr method TP FP FN Se PPV F1 jitMean jitStd runtime
for r = 1:nR
    rec = D.rec(r); conds = {'clean', 0, Inf};
    for ti = 1:numel(types), for s = 1:numel(snrs), conds(end+1, :) = {types{ti}, ti, snrs(s)}; end, end %#ok<AGROW>
    for c = 1:size(conds, 1)
        if strcmp(conds{c,1}, 'clean'), xn = rec.x; else, xn = makeNoisy(rec, conds{c,1}, conds{c,3}, fs, cfg.mainsF); end
        for mi = 1:nM
            oo = o; mm = methods{mi}; if strcmp(mm, 'pt-causal'), oo = oc; mm = 'pt'; end
            tic; pk = runDetector(mm, xn, fs, oo); tt = toc;
            e = evalPeaks(pk, rec.ref, fs, cfg.tolSec);
            res(end+1, :) = [r conds{c,2} conds{c,3} mi e.TP e.FP e.FN e.Se e.PPV e.F1 e.jitterMs tt]; %#ok<AGROW>
        end
    end
    say('  record %s done (%d/%d)\n', rec.name, r, nR);
end
hdr = {'record_idx','noise_type_idx_0clean','snr_dB','method_idx','TP','FP','FN','Se','PPV','F1','jitter_mean_ms','jitter_std_ms','runtime_s'};
writeTable(fullfile(cfg.outDir, 'tab07_detection_all_runs.csv'), hdr, num2cell(res));
R = res;
% ---- table: mean over records per condition (Se, PPV, F1) with bootstrap CI of F1
rows = {};
for mi = 1:nM
    for ti = 0:numel(types)
        for s = unique(res(res(:,2) == ti, 3))'
            m = res(:,4) == mi & res(:,2) == ti & res(:,3) == s; v = res(m, :);
            if isempty(v), continue; end
            ci = bootstrapCI(v(:,10), cfg.nBoot, 0.05, cfg.seed);
            tn = 'clean'; if ti > 0, tn = types{ti}; end
            rows(end+1, :) = {methods{mi}, tn, s, mean(v(:,8)), mean(v(:,9)), mean(v(:,10)), ci(1), ci(2), meanOmitNaN(v(:,11)), meanOmitNaN(v(:,12))}; %#ok<AGROW>
        end
    end
end
writeTable(fullfile(cfg.outDir, 'tab08_detection_summary.csv'), {'method','noise','snr_dB','Se','PPV','F1','F1_ci_low','F1_ci_high','jitter_mean_ms','jitter_std_ms'}, rows);
% ---- figure: F1 vs SNR per noise type
fig = newFig(cfg, 1100, 800); mk = {'o-','s-','^-','d--'}; col = {'b','r','g','k'};
for ti = 1:numel(types)
    subplot(2, 2, ti); hold on;
    for mi = 1:nM
        mu = zeros(size(snrs)); lo = mu; hi = mu;
        for s = 1:numel(snrs)
            v = res(res(:,4) == mi & res(:,2) == ti & res(:,3) == snrs(s), 10);
            mu(s) = mean(v); ci = bootstrapCI(v, cfg.nBoot, 0.05, cfg.seed); lo(s) = mu(s) - ci(1); hi(s) = ci(2) - mu(s);
        end
        errorbar(snrs, mu, lo, hi, [col{mi} mk{mi}]);
    end
    grid on; xlabel('SNR (dB)'); ylabel('F1'); ylim([0 1.05]); title(sprintf('Noise: %s', types{ti})); if ti == 1, legend(methods, 'Location', 'southeast'); end
end
saveFig(fig, cfg.outDir, 'fig12_f1_vs_snr');
% ---- statistics: per-record mean F1 over all noisy conditions, paired Wilcoxon vs Pan-Tompkins
pr = zeros(nR, nM);
for mi = 1:nM, for r = 1:nR, pr(r, mi) = mean(res(res(:,1) == r & res(:,4) == mi & res(:,2) > 0, 10)); end, end
say('  mean F1 over all noisy conditions (95%% bootstrap CI over records):\n');
for mi = 1:nM
    ci = bootstrapCI(pr(:, mi), cfg.nBoot, 0.05, cfg.seed); say('    %-10s %.3f [%.3f, %.3f]\n', methods{mi}, mean(pr(:, mi)), ci(1), ci(2));
end
rowsP = {};
for mi = [1 3 4]
    p = wilcoxonSignedRank(pr(:, 2), pr(:, mi)); rowsP(end+1, :) = {['pt vs ' methods{mi}], mean(pr(:,2)) - mean(pr(:,mi)), p}; %#ok<AGROW>
    say('    Wilcoxon pt vs %-9s: mean difference %+.3f, p = %.4f (n = %d records)\n', methods{mi}, mean(pr(:,2)) - mean(pr(:,mi)), p, nR);
end
writeTable(fullfile(cfg.outDir, 'tab09_paired_tests.csv'), {'comparison','mean_F1_difference','wilcoxon_p'}, rowsP);
% ---- tolerance sensitivity (Pan-Tompkins, 6 dB, all noise types)
rowsT = {};
for tol = cfg.tolSweep
    f1 = zeros(0,1);
    for r = 1:nR, for ti = 1:numel(types)
        xn = makeNoisy(D.rec(r), types{ti}, 6, fs, cfg.mainsF); pk = runDetector('pt', xn, fs, o);
        f1(end+1,1) = evalPeaks(pk, D.rec(r).ref, fs, tol).F1; %#ok<AGROW>
    end, end
    rowsT(end+1, :) = {tol, mean(f1)}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab10_tolerance_sensitivity.csv'), {'tolerance_s','mean_F1_PT_6dB'}, rowsT);
say('  tolerance sensitivity (PT, 6 dB): %s\n', mat2str(cell2mat(rowsT), 3));
% ---- overlay figure with TP / FP / FN
rec = D.rec(1); xn = makeNoisy(rec, 'em', 6, fs, cfg.mainsF); [pk, xc] = runDetector('pt', xn, fs, o); e = evalPeaks(pk, rec.ref, fs, cfg.tolSec);
a = 1; b = min(numel(xc), round(20*fs)); t = (a:b)'/fs;
fig = newFig(cfg, 1100, 450); plot(t, xc(a:b), 'Color', [.3 .3 .3]); hold on; legLabels = {'filtered ECG'};
tp = pk(e.isTP & pk <= b); fp = pk(~e.isTP & pk <= b); fn = rec.ref(~e.refMatched & rec.ref <= b);
if ~isempty(tp), plot(tp/fs, xc(tp), 'go', 'MarkerFaceColor', 'g'); legLabels{end+1} = 'true positive'; end
if ~isempty(fp), plot(fp/fs, xc(fp), 'rs', 'MarkerFaceColor', 'r'); legLabels{end+1} = 'false positive'; end
if ~isempty(fn), plot(fn/fs, xc(fn), 'bv', 'MarkerFaceColor', 'b'); legLabels{end+1} = 'missed (FN)'; end
legend(legLabels); xlabel('Time (s)'); ylabel('mV'); grid on;
title(sprintf('Pan-Tompkins on record %s with electrode-motion noise at 6 dB: TP %d, FP %d, FN %d', rec.name, e.TP, e.FP, e.FN));
saveFig(fig, cfg.outDir, 'fig13_detection_overlay');
% ---- official NSTDB noisy records (real data only)
if strcmp(D.source, 'physionet') && cfg.useNSTDBRecords
    rowsN = {}; dn = fullfile(cfg.dataDir, 'nstdb'); tags = {'e24','e18','e12','e06','e00','e_6'}; snrv = [24 18 12 6 0 -6];
    for base = {'118','119'}
        for k = 1:numel(tags)
            nmr = [base{1} tags{k}];
            if ~ecgFetch('nstdb', nmr, {'hea','dat','atr'}, dn), continue; end
            % NSTDB records start with 5 clean minutes; the noise is added afterwards, so score 300 s .. 300 s + 2*durSec
            [s, f2] = ecgReadRecord(fullfile(dn, nmr)); s0 = round(300*f2); s1 = min(size(s,1), s0 + round(2*cfg.durSec*f2));
            if s1 <= s0 + round(60*f2), continue; end
            x = s(s0+1:s1, 1);
            [as, ac] = ecgReadAnn(fullfile(dn, [nmr '.atr'])); ref = as(isBeatCode(ac) & as > s0 & as <= s1) - s0;
            for mi = 1:3
                pk = runDetector(methods{mi}, x, f2, o); e = evalPeaks(pk, ref, f2, cfg.tolSec);
                rowsN(end+1, :) = {nmr, snrv(k), methods{mi}, e.Se, e.PPV, e.F1}; %#ok<AGROW>
            end
        end
    end
    if ~isempty(rowsN), writeTable(fullfile(cfg.outDir, 'tab11_nstdb_official_records.csv'), {'record','snr_dB','method','Se','PPV','F1'}, rowsN); say('  scored %d official NSTDB rows\n', size(rowsN,1)); end
end
end
