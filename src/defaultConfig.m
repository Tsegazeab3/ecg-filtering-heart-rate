function cfg = defaultConfig()
% DEFAULTCONFIG  All tunable settings for the project in one place.
cfg.useSynthetic = false;          % true: skip PhysioNet and use synthetic ECG (offline self-test)
cfg.dataDir   = 'data';
cfg.outDir    = 'results';
cfg.records   = {'100','101','103','105','106','108','119','200','203','207','215','228'};
cfg.nSynth    = 6;                 % number of synthetic records when useSynthetic = true
cfg.durSec    = 300;               % seconds analysed per record (max 1800 for MIT-BIH)
cfg.mainsF    = 60;                % mains frequency of the MIT-BIH recordings (measured at 59.99 Hz in Exp 1)
cfg.noiseTypes = {'bw','em','ma','pl'};   % baseline wander, electrode motion, muscle, power-line
cfg.snrList   = [24 18 12 6 0 -6];
cfg.tolSec    = 0.1;               % beat-matching tolerance
cfg.tolSweep  = [0.05 0.1 0.15];
cfg.hpFc      = 0.5;  cfg.notchQ = 30;  cfg.lpFc = 40;
cfg.nBoot     = 2000;
cfg.useNSTDBRecords = true;        % also score the official noisy records 118e* and 119e*
cfg.runPPG    = true;              % optional BIDMC PPG extension (needs internet)
cfg.showFigs  = false;             % false: figures are only saved to disk
cfg.seed      = 1;
end
