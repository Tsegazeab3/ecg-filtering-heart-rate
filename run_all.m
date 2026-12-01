% RUN_ALL  Regenerate every table and figure of the ECG project.
%   Usage (MATLAB): open this folder, then type   run_all
%   Settings live in src/defaultConfig.m.  To override from the command line, set a struct first:
%       cfgOverride = struct('durSec', 120, 'useSynthetic', true);  run_all
%   Outputs: results/summary.txt (key numbers), results/tab*.csv (tables), results/fig*.png (figures).
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
cd(here); addpath(fullfile(here, 'src')); setupPaths();
cfg = defaultConfig();
if exist('cfgOverride', 'var')
    fn = fieldnames(cfgOverride); for i = 1:numel(fn), cfg.(fn{i}) = cfgOverride.(fn{i}); end
end
clear cfgOverride      % consume the override so the next plain run_all uses the defaults
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
say('init', fullfile(cfg.outDir, 'summary.txt'));
if strcmp(cfg.outDir, 'results_selftest'), say('NOTE: test settings are active (synthetic data).\n'); end
say('ECG filtering and heart-rate detection project  (%s)\n', datestr(now));
say('Educational signal-processing project, not a diagnostic system. No clinical claims.\n');
tAll = tic; D = loadData(cfg);
say('Data source: %s | records: %d | fs = %g Hz | %g s per record\n', D.source, numel(D.rec), D.fs, cfg.durSec);
steps = {@exp01_noiseAnalysis, @exp02_filterDesign, @exp03_denoisers, @exp04_detectors, @exp05_bpmHrv, @exp06_sqi, @exp07_systems, @exp08_ppg};
for i = 1:numel(steps)
    try
        steps{i}(D, cfg);
    catch err
        say('  !! %s failed: %s\n', func2str(steps{i}), err.message);
    end
end
say('\nFinished in %.1f s. Results are in %s/\n', toc(tAll), cfg.outDir);
