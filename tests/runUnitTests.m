function runUnitTests()
% RUNUNITTESTS  Assertions for the core building blocks. Prints PASS/FAIL per test.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'src')); setupPaths();
nfail = 0; fs = 360;
    function check(name, cond)
        if cond, fprintf('  PASS  %s\n', name); else, fprintf('  FAIL  %s\n', name); nfail = nfail + 1; end
    end
% 1. WFDB reader agrees with the python wfdb library (fixture written by python)
[sig, f] = ecgReadRecord(fullfile(here, 'tst')); ref = dlmread(fullfile(here, 'tst_ref.csv'));
check('ecgReadRecord matches python wfdb', f == 360 && max(abs(sig(:) - ref(:))) < 1e-9);
[s, c] = ecgReadAnn(fullfile(here, 'tst.atr'));
check('ecgReadAnn positions and codes', isequal(s', [101 451 801 1201 1901 4001 5000]) && isequal(c', [1 5 1 8 1 13 1]));
[s2, ~] = ecgReadAnn(fullfile(here, 'tsk.atr')); check('ecgReadAnn handles long gaps (SKIP)', isequal(s2', [11 5001 200001]));
% 2. notch design equals scipy.signal.iirnotch(50, 30, 360)
[b, a] = notchCoef(50, fs, 30);
check('notchCoef equals iirnotch reference', max(abs(b - [0.9856631 -1.26714406 0.9856631])) < 1e-6 && max(abs(a - [1 -1.26714406 0.9713262])) < 1e-6);
% 3. evaluation logic
m = evalPeaks([100 200 305 900], [100 200 300 400], 360, 0.1);
check('evalPeaks TP/FP/FN', m.TP == 3 && m.FP == 1 && m.FN == 1);
% 4. statistics against scipy reference values
a1 = [1.83 0.88 0.69 1.45 2.1 0.3 1.1 1.9 0.5 0.77]; b1 = [1.5 0.9 0.1 1.0 1.8 0.35 0.6 1.0 0.2 0.1];
check('wilcoxonSignedRank equals scipy (p = 0.009765625)', abs(wilcoxonSignedRank(a1, b1) - 0.009765625) < 1e-9);
% 5. streaming biquads equal batch filtering
[x, rpk] = ecgSynth(fs, 30, 70, 3); sos = ecgChainSOS(fs, struct('hpFc', 0.5, 'notchF', 50, 'notchQ', 30, 'lpFc', 40));
zi = zeros(2, size(sos,1)); y = zeros(size(x));
for k = 1:100:numel(x), j = min(numel(x), k+99); [y(k:j), zi] = sosApply(sos, x(k:j), zi); end
check('block streaming equals batch filtering', max(abs(y - sosApply(sos, x))) < 1e-12);
[bb, aa] = butter(2, 0.5/(fs/2), 'high'); y1 = filtfilt(bb, aa, x); y2 = sosFiltFilt(butterSOS(2, 0.5, fs, 'high'), x);
check('sosFiltFilt equals filtfilt (interior)', max(abs(y1(2000:end-2000) - y2(2000:end-2000))) < 1e-5);
% 6. detectors find the planted beats in clean synthetic ECG
xc = sosFiltFilt(sos, x);
check('Pan-Tompkins F1 > 0.99 on clean ECG', evalPeaks(panTompkins(xc, fs, false), rpk, fs, 0.1).F1 > 0.99);
check('simple detector F1 > 0.99 on clean ECG', evalPeaks(detectSimple(xc, fs), rpk, fs, 0.1).F1 > 0.99);
check('wavelet detector F1 > 0.99 on clean ECG', evalPeaks(detectWavelet(xc, fs), rpk, fs, 0.1).F1 > 0.99);
% 7. noise scaling hits the requested SNR
nz = synthNoise('em', numel(x), fs, 1); y = addNoiseSNR(x, nz, 6);
check('addNoiseSNR gives 6 dB', abs(10*log10(var(x)/var(y - x)) - 6) < 1e-6);
% 8. BPM arithmetic: 72 BPM beats -> 72 BPM
pk = round((0.5:60/72:59)' * fs); bp = bpmWindows(pk, 60*fs, fs, 10);
check('bpmWindows recovers 72 BPM', all(abs(bp - 72) < 0.5));
% 9. starlet transform is exact when nothing is thresholded away
check('starletDenoise keeps a clean smooth signal', norm(starletDenoise(sin(2*pi*(1:2000)'/400), 4, 'soft') - sin(2*pi*(1:2000)'/400)) / sqrt(2000/2) < 0.1);
% 10. adaptive notch removes a constant-offset tone better than doing nothing
mn = makeMains(numel(x), fs, 50.2, 0.3, 0, 20); e = lmsNotch(x + mn, trackMains(x + mn, fs, 50, 2), fs, 0.02);
check('tracked LMS notch cuts mains by > 20 dB', 10*log10(sum((e - x).^2) / sum(mn.^2)) < -20);
if nfail == 0, fprintf('All unit tests passed.\n'); else, error('%d unit test(s) failed', nfail); end
end
