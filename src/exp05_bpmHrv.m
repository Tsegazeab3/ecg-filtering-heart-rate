function exp05_bpmHrv(D, cfg)
% EXP05  Heart rate (BPM) accuracy, Bland-Altman agreement, worked example, HRV and error sensitivity.
fs = D.fs; say('\n=== Exp 5: BPM and HRV ===\n'); nR = numel(D.rec); win = 10;
o = struct('hpFc', cfg.hpFc, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc, 'causal', false);
conds = {'clean', 'clean', Inf; 'em 6 dB', 'em', 6; 'ma 6 dB', 'ma', 6};
allD = cell(size(conds,1), 1); allM = allD; rows = {};
for c = 1:size(conds, 1)
    dd = zeros(0,1); mm = zeros(0,1);
    for r = 1:nR
        rec = D.rec(r); n = numel(rec.x);
        if strcmp(conds{c,2}, 'clean'), xn = rec.x; else, xn = makeNoisy(rec, conds{c,2}, conds{c,3}, fs, cfg.mainsF); end
        pk = runDetector('pt', xn, fs, o);
        bd = bpmWindows(pk, n, fs, win); br = bpmWindows(rec.ref, n, fs, win); ok = ~isnan(bd) & ~isnan(br);
        e = bd(ok) - br(ok); dd = [dd; e]; mm = [mm; (bd(ok) + br(ok))/2]; %#ok<AGROW>
        rows(end+1, :) = {conds{c,1}, rec.name, mean(abs(e)), sqrt(mean(e.^2)), sum(ok), numel(bd)}; %#ok<AGROW>
    end
    allD{c} = dd; allM{c} = mm;
    say('  %-8s: BPM MAE %.2f, RMSE %.2f (n = %d windows of %d s), bias %+.2f BPM\n', conds{c,1}, mean(abs(dd)), sqrt(mean(dd.^2)), numel(dd), win, mean(dd));
end
writeTable(fullfile(cfg.outDir, 'tab12_bpm_error_per_record.csv'), {'condition','record','MAE_BPM','RMSE_BPM','windows_compared','windows_total'}, rows);
fig = newFig(cfg, 1100, 420);
for c = 1:size(conds, 1)
    subplot(1, size(conds,1), c); dd = allD{c}; mm = allM{c}; plot(mm, dd, '.'); hold on; bias = mean(dd); sd = std(dd);
    xl = [min(mm) max(mm)]; if diff(xl) == 0, xl = xl + [-1 1]; end
    plot(xl, [bias bias], 'k-'); plot(xl, [bias+1.96*sd bias+1.96*sd], 'r--'); plot(xl, [bias-1.96*sd bias-1.96*sd], 'r--'); grid on;
    xlabel('mean of detected and reference BPM'); ylabel('detected - reference (BPM)'); title(sprintf('%s: bias %.2f, LoA [%.2f, %.2f]', conds{c,1}, bias, bias-1.96*sd, bias+1.96*sd));
end
saveFig(fig, cfg.outDir, 'fig14_bland_altman');
% ---- worked numerical example (clean record 1)
rec = D.rec(1); pk = runDetector('pt', rec.x, fs, o); k = find(diff(pk) > 0.4*fs, 1); k = max(k, 1);
rr = (pk(k+1) - pk(k)) / fs; allrr = cleanRR(pk, fs);
fid = fopen(fullfile(cfg.outDir, 'worked_bpm_example.txt'), 'w');
fprintf(fid, 'Worked BPM example, record %s, fs = %g Hz\n', rec.name, fs);
fprintf(fid, 'Two successive R peaks at samples %d and %d\n', pk(k), pk(k+1));
fprintf(fid, 'RR = (%d - %d) / %g = %d / %g = %.4f s\n', pk(k+1), pk(k), fs, pk(k+1)-pk(k), fs, rr);
fprintf(fid, 'Instantaneous BPM = 60 / RR = 60 / %.4f = %.2f BPM\n', rr, 60/rr);
fprintf(fid, 'Average BPM over the record = 60 / mean(RR) = 60 / %.4f = %.2f BPM (median-based: %.2f BPM)\n', mean(allrr), 60/mean(allrr), 60/median(allrr));
fclose(fid); say('  worked example saved: RR = %.4f s -> %.2f BPM\n', rr, 60/rr);
% ---- HRV: reference annotations vs detected (clean and noisy)
rowsH = {}; rec = D.rec(1);
sets = {'reference annotations', rec.ref; 'detected (clean)', runDetector('pt', rec.x, fs, o); ...
        'detected (em 6 dB)', runDetector('pt', makeNoisy(rec, 'em', 6, fs, cfg.mainsF), fs, o)};
for i = 1:size(sets, 1)
    [rr, ok] = cleanRR(sets{i,2}, fs); h = hrvMetrics(rr(ok));
    rowsH(end+1, :) = {sets{i,1}, h.n, h.meanHR, h.SDNN_ms, h.RMSSD_ms, h.pNN50, h.LFHF}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab13_hrv.csv'), {'source','n_intervals','mean_HR_BPM','SDNN_ms','RMSSD_ms','pNN50_pct','LF_HF'}, rowsH);
[rr, ok] = cleanRR(rec.ref, fs); rrr = rr(ok);
fig = newFig(cfg, 600, 560); plot(rrr(1:end-1), rrr(2:end), '.'); axis equal; grid on; xlabel('RR_n (s)'); ylabel('RR_{n+1} (s)'); title('Poincare plot (annotated beats)');
saveFig(fig, cfg.outDir, 'fig15_poincare');
% ---- how detection errors corrupt HRV: delete k beats, insert k spurious beats
base = rec.ref; hb = hrvMetrics(cleanRR(base, fs)); rowsE = {'none', 0, hb.SDNN_ms, hb.RMSSD_ms, 0, 0};
seedRNG(cfg.seed);
for k = [1 3 5 10]
    p = base; idx = sort(randperm(numel(p) - 2, k) + 1); p(idx) = [];                       % missed beats
    [r1, o1] = cleanRR(p, fs); hm = hrvMetrics(r1(o1));
    p = base; ins = sort(randperm(numel(base) - 1, k)); extra = round((base(ins) + base(ins+1)) / 2 + 0.15*fs*randn(k,1)); p = sort([p; extra]);   % false beats
    [r2, o2] = cleanRR(p, fs); hf = hrvMetrics(r2(o2));
    rowsE(end+1, :) = {sprintf('%d missed', k), k, hm.SDNN_ms, hm.RMSSD_ms, 100*(hm.RMSSD_ms/hb.RMSSD_ms - 1), 100*(hm.SDNN_ms/hb.SDNN_ms - 1)}; %#ok<AGROW>
    rowsE(end+1, :) = {sprintf('%d false', k), k, hf.SDNN_ms, hf.RMSSD_ms, 100*(hf.RMSSD_ms/hb.RMSSD_ms - 1), 100*(hf.SDNN_ms/hb.SDNN_ms - 1)}; %#ok<AGROW>
end
writeTable(fullfile(cfg.outDir, 'tab14_hrv_error_sensitivity.csv'), {'error_injected','k','SDNN_ms','RMSSD_ms','RMSSD_change_pct','SDNN_change_pct'}, rowsE);
say('  HRV sensitivity: RMSSD %.1f ms with perfect beats, %.1f ms after 5 false beats (%+.0f%%)\n', hb.RMSSD_ms, rowsE{end-1,4}, rowsE{end-1,5});
end
