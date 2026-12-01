% SELFTEST  Fast offline check (synthetic ECG, no downloads). Runs the unit tests, then the whole pipeline.
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
cd(here); addpath(fullfile(here, 'src')); addpath(fullfile(here, 'tests')); setupPaths();
runUnitTests();
cfgOverride = struct('useSynthetic', true, 'durSec', 90, 'nSynth', 4, 'snrList', [12 0], 'nBoot', 300, ...
                     'outDir', 'results_selftest', 'runPPG', false);
run_all;
clear cfgOverride   % so that a later run_all uses the real settings
