function exp03_denoisers(D, cfg)
% EXP03  Compare denoising strategies at 12 dB input SNR.
%   Real records are not noise-free, so the raw record is NOT used as the "clean" target. Instead each method M
%   is run twice: on the noisy record and on the untouched record.
%     noise SNR improvement = ||xn - x||^2 / ||M(xn) - M(x)||^2   (how much of the INJECTED noise survives)
%     beat-shape distortion = median per-beat PRD of M(x) against x, after removing a line from each beat
%                             (what the method does to QRS/ST/T morphology; slow wander is ignored)
%   ANC rows are ORACLE upper bounds: they use the noise record as the reference signal.
fs = D.fs; nrec = min(3, numel(D.rec)); say('\n=== Exp 3: denoising comparison (12 dB input) ===\n');
types = {'bw','em','ma','pl'};
names = {'chain zero-phase','chain causal (delay-compensated)','median baseline + notch + LP','chain + starlet soft','chain + starlet hard','oracle NLMS ANC','oracle RLS ANC'};
hasW = exist('wdenoise', 'file') == 2;
if hasW, names{end+1} = 'wdenoise sym4 (toolbox)'; end
nm = numel(names); acc = zeros(numel(types), nm, 5); cnt = zeros(numel(types), nm);
sosFull = ecgChainSOS(fs, struct('hpFc', cfg.hpFc, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc));
sosHP = ecgChainSOS(fs, struct('hpFc', cfg.hpFc, 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', []));
sosNL = ecgChainSOS(fs, struct('hpFc', [], 'notchF', cfg.mainsF, 'notchQ', cfg.notchQ, 'lpFc', cfg.lpFc));
    function ys = applyAll(inp, z, ref)
        ys = cell(1, nm); n = numel(inp);
        ys{1} = sosFiltFilt(sosFull, inp);
        yc = sosApply(sosFull, inp); sh = round(median(ones(5,1)) * 0); ys{2} = yc;
        ys{3} = sosFiltFilt(sosNL, medianBaselineRemove(inp, fs));
        base = sosFiltFilt(sosHP, inp);
        ys{4} = starletDenoise(base, 5, 'soft'); ys{5} = starletDenoise(base, 5, 'hard');
        if ~isempty(z)
            L = 8; R = zeros(n, L); for j = 1:L, R(j:end, j) = z(1:end-j+1); end
            ys{6} = adaptiveCancel(inp, R, 'nlms', 0.02, L*var(z));
            ys{7} = adaptiveCancel(inp, R, 'rls', 0.9999, 1);
        else
            ys{6} = NaN; ys{7} = NaN;
        end
        if hasW, ys{8} = wdenoise(inp, 5, 'Wavelet', 'sym4', 'DenoisingMethod', 'UniversalThreshold', 'ThresholdRule', 'Soft'); end
    end
for ti = 1:numel(types)
    for r = 1:nrec
        rec = D.rec(r); x = rec.x; xn = makeNoisy(rec, types{ti}, 12, fs, cfg.mainsF);
        z = []; if ~strcmp(types{ti}, 'pl'), z = rec.nz.(types{ti}); end
        yN = applyAll(xn, z, rec.ref); yC = applyAll(x, z, rec.ref);
        % causal chain: compensate its own delay, estimated on the clean record
        dl = qrsDelay(yC{1}, yC{2}, rec.ref, fs); sh = max(0, round(dl/1000*fs));
        yN{2} = [yN{2}(sh+1:end); zeros(sh,1)]; yC{2} = [yC{2}(sh+1:end); zeros(sh,1)];
        ein = xn - x; ein = ein - mean(ein);
        for k = 1:nm
            if isscalar(yN{k}) && isnan(yN{k}), continue; end
            eo = yN{k} - yC{k}; eo = eo - mean(eo); 
            snri = 10*log10(sum(ein.^2) / max(sum(eo.^2), eps));
            prdN = 100 * sqrt(sum(eo.^2) / sum((yC{k} - mean(yC{k})).^2));
            prdC = beatShapeDistortion(x, yC{k}, rec.ref, fs);
            cc = corrcoef(yN{k}, yC{k}); md = distortionMetrics(yC{k}, yC{k}, yN{k}, rec.ref, fs);
            acc(ti, k, :) = squeeze(acc(ti, k, :)) + [snri; prdN; cc(1,2); md.RampErrPct; prdC]; cnt(ti, k) = cnt(ti, k) + 1;
        end
    end
end
rows = {};
for ti = 1:numel(types)
    for k = 1:nm
        if cnt(ti,k) == 0, continue; end
        v = squeeze(acc(ti, k, :))' / cnt(ti, k);
        rows(end+1, :) = {types{ti}, names{k}, v(1), v(2), v(3), v(4), v(5)}; %#ok<AGROW>
    end
end
writeTable(fullfile(cfg.outDir, 'tab06_denoisers.csv'), {'noise','method','noise_SNR_improvement_dB','residual_noise_PRD_pct','correlation_noisy_vs_clean_output','R_amplitude_error_pct','beat_shape_distortion_of_clean_pct'}, rows);
fig = newFig(cfg, 1100, 520); S = squeeze(acc(:,:,1)) ./ max(cnt, 1); S(cnt == 0) = NaN; bar(S); set(gca, 'XTickLabel', types);
legend(names, 'Location', 'eastoutside'); ylabel('Noise SNR improvement (dB)'); grid on; title('Denoising at 12 dB input SNR (oracle ANC = upper bound)');
saveFig(fig, cfg.outDir, 'fig11_denoisers');
for ti = 1:numel(types)
    [~, kb] = max(S(ti, :)); say('  %-3s: best noise SNR improvement %.1f dB (%s); practical chain %.1f dB with %.1f%% beat-shape distortion\n', types{ti}, S(ti, kb), names{kb}, S(ti, 1), squeeze(acc(ti,1,5))/max(cnt(ti,1),1));
end
end
