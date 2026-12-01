function ok = ecgFetch(db, rec, exts, dataDir)
% ECGFETCH  Download missing PhysioNet files for one record. Returns true if all exist.
%   ok = ecgFetch('mitdb', '100', {'hea','dat','atr'}, 'data/mitdb')
ver = struct('mitdb', '1.0.0', 'nstdb', '1.0.0', 'bidmc', '1.0.0');
if ~exist(dataDir, 'dir'), mkdir(dataDir); end
ok = true;
for k = 1:numel(exts)
    local = fullfile(dataDir, [rec '.' exts{k}]);
    d = dir(local);
    if ~isempty(d) && d(1).bytes > 0, continue; end
    url = sprintf('https://physionet.org/files/%s/%s/%s.%s', db, ver.(db), rec, exts{k});
    try
        if exist('websave', 'file') == 2 || exist('websave', 'builtin') == 5
            websave(local, url);
        else
            urlwrite(url, local); %#ok<URLWR>
        end
    catch
        ok = false;
    end
    d = dir(local);
    if isempty(d) || d(1).bytes == 0
        ok = false;
        if exist(local, 'file'), delete(local); end
    end
end
end
