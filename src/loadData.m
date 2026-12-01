function D = loadData(cfg)
% LOADDATA  Load MIT-BIH records, annotations and NSTDB noise (downloading what is missing).
%   D.fs, D.rec(i).name/.x/.ref/.nz.(bw|em|ma), D.source ('physionet' or 'synthetic').
D.fs = 360; D.rec = struct('name', {}, 'x', {}, 'ref', {}, 'nz', {}); D.source = 'physionet';
n = round(cfg.durSec * D.fs);
if ~cfg.useSynthetic
    dm = fullfile(cfg.dataDir, 'mitdb'); dn = fullfile(cfg.dataDir, 'nstdb');
    nzAll = struct(); okNoise = true;
    for t = {'bw','em','ma'}
        if ~ecgFetch('nstdb', t{1}, {'hea','dat'}, dn), okNoise = false; break; end
        s = ecgReadRecord(fullfile(dn, t{1})); nzAll.(t{1}) = s(:,1);
    end
    for i = 1:numel(cfg.records)
        r = cfg.records{i};
        if ~ecgFetch('mitdb', r, {'hea','dat','atr'}, dm), say('  could not fetch record %s, skipping\n', r); continue; end
        [s, fs] = ecgReadRecord(fullfile(dm, r)); x = s(1:min(n, size(s,1)), 1);
        [as, ac] = ecgReadAnn(fullfile(dm, [r '.atr']));
        ref = as(isBeatCode(ac) & as <= numel(x));
        k = numel(D.rec) + 1; D.fs = fs;
        D.rec(k).name = r; D.rec(k).x = x; D.rec(k).ref = ref;
    end
    if isempty(D.rec) || ~okNoise
        say('PhysioNet data unavailable -> falling back to synthetic data.\n');
        cfg.useSynthetic = true; D.rec = D.rec([]);
    else
        for k = 1:numel(D.rec)
            for t = {'bw','em','ma'}
                z = nzAll.(t{1}); m = numel(D.rec(k).x);
                off = 1 + mod(k * 104729, max(1, numel(z) - m));    % deterministic, record-specific segment
                D.rec(k).nz.(t{1}) = z(off:off+m-1);
            end
        end
    end
end
if cfg.useSynthetic
    D.source = 'synthetic';
    for k = 1:cfg.nSynth
        [x, ref] = ecgSynth(D.fs, cfg.durSec, 60 + 6*k, 100 + k);
        D.rec(k).name = sprintf('syn%02d', k); D.rec(k).x = x; D.rec(k).ref = ref;
        for t = {'bw','em','ma'}
            D.rec(k).nz.(t{1}) = synthNoise(t{1}, numel(x), D.fs, 10*k + double(t{1}(1)));
        end
    end
end
end
