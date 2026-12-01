function exp06_sqi(D, cfg)
% EXP06  Signal quality index: does gating bad windows reduce BPM error?
fs = D.fs; win = 10; say('\n=== Exp 6: signal quality index ===\n');
o = struct('hpFc', cfg.hpFc, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc, 'causal', false);
nR = min(4, numel(D.rec)); S = zeros(0,1); E = zeros(0,1); T = zeros(0,1); shown = false;
for r = 1:nR
    rec = D.rec(r); n = numel(rec.x); xn = rec.x; i1 = round(n/3); i2 = round(2*n/3);       % corrupt the middle third
    seg = addNoiseSNR(rec.x(i1:i2), rec.nz.ma(i1:i2) + rec.nz.em(i1:i2), -6); xn(i1:i2) = seg;
    [pk, xc] = runDetector('pt', xn, fs, o);
    q = signalQuality(xc, pk, fs, win); bd = bpmWindows(pk, n, fs, win); br = bpmWindows(rec.ref, n, fs, win);
    nw = min([numel(q.score) numel(bd) numel(br)]);
    err = abs(bd(1:nw) - br(1:nw)); err(isnan(bd(1:nw))) = 60;            % no estimate counts as a large error
    S = [S; q.score(1:nw)]; E = [E; err]; T = [T; ((1:nw)' - 0.5) * win]; %#ok<AGROW>
    if ~shown
        fig = newFig(cfg, 1000, 560); shown = true; tt = (0:n-1)'/fs;
        subplot(2,1,1); plot(tt, xc, 'k'); hold on; yl = ylim; plot([i1 i2]/fs, [yl(1) yl(1)] + 0.02*diff(yl), 'r-', 'LineWidth', 4); xlabel('Time (s)'); ylabel('mV'); title('ECG with a corrupted middle third (red bar, -6 dB noise)');
        subplot(2,1,2); stairs(((0:nw-1)')*win, q.score(1:nw), 'b', 'LineWidth', 1.2); hold on; plot([0 n/fs], [0.8 0.8], 'r--'); ylim([0 1.05]); grid on; xlabel('Time (s)'); ylabel('SQI score'); title('Signal quality index (threshold 0.8)');
        saveFig(fig, cfg.outDir, 'fig16_sqi_timeline');
    end
end
thr = 0:0.05:0.95; rows = cell(numel(thr), 4);
for k = 1:numel(thr)
    keep = S >= thr(k); rows(k, :) = {thr(k), 100*mean(keep), meanOmitNaN(E(keep)), max([0, sum(keep)])};
end
writeTable(fullfile(cfg.outDir, 'tab15_sqi_gating.csv'), {'SQI_threshold','data_retained_pct','BPM_MAE_of_retained_windows','windows_kept'}, rows);
fig = newFig(cfg, 800, 420); plot(cell2mat(rows(:,2)), cell2mat(rows(:,3)), 'o-'); grid on; xlabel('Windows retained (%)'); ylabel('BPM MAE of retained windows'); title('Quality gating: error versus availability');
saveFig(fig, cfg.outDir, 'fig17_sqi_tradeoff');
k7 = find(thr >= 0.8 - 1e-9, 1); say('  all windows: MAE %.2f BPM | gated at SQI >= 0.8: MAE %.2f BPM, %.0f%% of windows kept\n', rows{1,3}, rows{k7,3}, rows{k7,2});
% ---- 6B natural data: ALL records, no added corruption. Windows with no BPM estimate are excluded from the error and counted.
S2 = zeros(0,1); E2 = zeros(0,1);
for r = 1:numel(D.rec)
    rec = D.rec(r); n = numel(rec.x); [pk, xc] = runDetector('pt', rec.x, fs, o);
    q = signalQuality(xc, pk, fs, win); bd = bpmWindows(pk, n, fs, win); br = bpmWindows(rec.ref, n, fs, win);
    nw = min([numel(q.score) numel(bd) numel(br)]);
    S2 = [S2; q.score(1:nw)]; E2 = [E2; abs(bd(1:nw) - br(1:nw))]; %#ok<AGROW>   % NaN where no estimate
end
rows2 = cell(numel(thr), 4);
for k = 1:numel(thr)
    keep = S2 >= thr(k) & ~isnan(E2); rows2(k, :) = {thr(k), 100*mean(S2 >= thr(k)), meanOmitNaN(E2(keep)), sum(keep)};
end
writeTable(fullfile(cfg.outDir, 'tab15b_sqi_natural_records.csv'), {'SQI_threshold','windows_retained_pct','BPM_MAE_of_retained_windows','windows_kept_with_estimate'}, rows2);
fig = newFig(cfg, 800, 420); plot(cell2mat(rows2(:,2)), cell2mat(rows2(:,3)), 'o-'); grid on; xlabel('Windows retained (%)'); ylabel('BPM MAE of retained windows'); title('Quality gating on the unmodified records (natural noise only)');
saveFig(fig, cfg.outDir, 'fig17b_sqi_natural');
say('  natural records (%d windows, %d without a BPM estimate): MAE %.2f BPM at SQI >= 0 | %.2f BPM at SQI >= 0.8 with %.0f%% of windows kept\n', numel(S2), sum(isnan(E2)), rows2{1,3}, rows2{k7,3}, rows2{k7,2});
end
