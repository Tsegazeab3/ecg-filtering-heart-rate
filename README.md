# ECG Signal Filtering and Heart-Rate Detection (MATLAB)

Educational DSP project: clean a noisy ECG, detect R peaks, compute BPM and HRV, and measure how robust each method is.
Not a diagnostic system. Make no clinical claims from the results.

## Quick start

1. Unzip, open MATLAB in the `ecg_project` folder.
2. Offline check (about 1 minute, no internet, synthetic ECG): `selfTest`
3. Real run (downloads MIT-BIH and NSTDB from PhysioNet on first use, about 100 MB): `run_all`
4. Everything lands in `results/`: `summary.txt` (key numbers), `tab*.csv` (tables), `fig*.png` (figures).

Settings (records, SNR list, tolerance, seconds per record, 50 or 60 Hz) are all in `src/defaultConfig.m`.
Override without editing: `cfgOverride = struct('durSec',120,'records',{{'100','119'}}); run_all`

If a download fails (firewall), download the files by hand into `data/mitdb/` and `data/nstdb/`:
- https://physionet.org/content/mitdb/1.0.0/  (each record needs .hea, .dat, .atr)
- https://physionet.org/content/nstdb/1.0.0/  (bw, em, ma: .hea and .dat; 118e24 ... 119e_6 also need .atr)
- https://physionet.org/content/bidmc/1.0.0/  (optional PPG: bidmc_csv/bidmc_01_Signals.csv into data/bidmc/)

## Requirements

MATLAB with the Signal Processing Toolbox (butter, ellip, fir1, kaiser, freqz, grpdelay, zplane, zp2sos, sos2tf, medfilt1, resample).
No Wavelet, Statistics or WFDB toolbox is needed: the WFDB reader, wavelet transforms, bootstrap, Wilcoxon test, Lomb-Scargle and Welch PSD are implemented in `src/`.
If the Wavelet Toolbox exists, `wdenoise` is added automatically to the denoiser comparison.

## What each experiment produces (map to the brief and to report sections)

| Step | File | Outputs |
|---|---|---|
| Noise analysis (brief: plot raw, identify interference) | exp01 | fig01-03, tab01 |
| Filter design, specs, frequency responses, pole-zero, before/after spectra | exp02 | fig04-10, tab02-05 |
| Denoising comparison incl. wavelet and adaptive cancellers | exp03 | fig11, tab06 |
| R-peak detection (3 detectors + causal), SNR curves, statistics, overlays | exp04 | fig12-13, tab07-11 |
| BPM, Bland-Altman, worked example, HRV, error sensitivity | exp05 | fig14-15, tab12-14, worked_bpm_example.txt |
| Signal quality index and gating | exp06 | fig16-17, tab15 |
| Streaming, latency, runtime, sampling rate, quantisation, ablation, causal vs offline | exp07 | fig18-19, tab16-20 |
| PPG extension | exp08 | fig20, tab21 |

Minimum deliverables from the brief: raw/filtered plots (fig09), filter specs and responses (tab02, fig04-05), spectrum before/after (fig10),
peaks overlaid (fig13), BPM with numerical working (worked_bpm_example.txt), code and report.

## Code map (src/)

- Data: `ecgReadRecord`, `ecgReadAnn`, `ecgFetch`, `loadData`, `ecgSynth`, `synthNoise`, `makeNoisy`, `addNoiseSNR`, `makeMains`
- Filters: `designBaseline`, `notchCoef`, `ecgChainSOS`, `sosApply` (causal, streaming state), `sosFiltFilt` (zero-phase), `medianBaselineRemove`, `adaptiveCancel` (LMS/NLMS/RLS), `lmsNotch`, `trackMains`, `starletDenoise`
- Detection: `detectSimple`, `panTompkins` (adaptive thresholds, T-wave check, search-back), `detectWavelet`, `runDetector`
- Metrics: `evalPeaks`, `distortionMetrics`, `bpmWindows`, `cleanRR`, `hrvMetrics`, `lombScargle`, `signalQuality`, `bootstrapCI`, `wilcoxonSignedRank`
- Fixed point: `quantiseSignal`, `quantiseSOS`

## Verification status (be honest about this in the report)

Verified (GNU Octave 8.4 in a sandbox; MATLAB itself was not available there):
- `tests/runUnitTests.m`: 15 checks pass, including exact agreement of the WFDB reader with the Python `wfdb` library on a format-212 record and annotation file, the notch design against `scipy.signal.iirnotch`, the Wilcoxon test against `scipy.stats.wilcoxon`, and streaming equals batch filtering.
- `selfTest` runs all 8 experiments end to end on synthetic ECG and writes every table and figure.
- The real-data code path (header parsing, 212 decoding, annotations, NSTDB noise, official 118e/119e records) ran end to end on WFDB files written by the Python `wfdb` package.
- Sanity check on a real 5-minute MIT-BIH segment (the one bundled with SciPy): all three detectors agree with the independent `wfdb` xqrs detector on about 98 percent of its beats (Se 0.98 to 0.99). Extra detections there were wide ventricular beats that xqrs skipped. This is a cross-check, not expert ground truth.

Not verified here:
- The PhysioNet download step itself (the sandbox had no access to physionet.org) and the numbers you will get on the 12 MIT-BIH records. Synthetic ECG is far easier than real data, so near-perfect scores in `selfTest` mean only that the code runs.
- The BIDMC CSV column layout (the code looks for columns named PLETH and II; if it fails it falls back to synthetic PPG and says so).
- Behaviour in MATLAB specifically. The code avoids Octave-only syntax and toolbox-only helpers, but run `selfTest` first and tell your team if anything errors.

## Things to state in the report (limitations and design notes)

- SNR is defined as var(clean ECG) / var(added noise) on the whole record, not the NSTDB definition. Noise records come from NSTDB (bw, em, ma). 'pl' is synthetic power-line interference at cfg.mainsF (60 Hz) with 0.3 Hz drift, added on top of the real 60 Hz line already in the records, because MIT-BIH was recorded at 60 Hz and the UAE grid is 50 Hz.
- Real records are not noise-free, so the raw record is never used as the "clean" target. Exp 2B and Exp 3 run each method on the noisy record and on the untouched record: noise SNR improvement = ||xn - x||^2 / ||M(xn) - M(x)||^2 (how much injected noise survives), and beat-shape distortion = median per-beat PRD of M(x) against x after removing a line from each beat (what the method does to QRS/ST/T morphology; slow wander is ignored).
- The ANC results use the noise record as the reference signal: an oracle upper bound, not a realistic system.
- The adaptive notch needs a mains frequency estimate (`trackMains`). When the frequency is exactly nominal, a plain notch is slightly better; the adaptive version wins when the frequency is offset or drifting.
- Direct-form biquads for the 0.5 Hz high-pass become unstable below about 14 coefficient bits. That is a genuine finding of the quantisation study; a real fixed-point design would use a different structure or scaling.
- The SQI weights and the 0.8 threshold are heuristics; report the full gating curve (fig17), not only one threshold.
- Paired tests are over records (n = number of records). Report the n and the exact p-values.
- Records 102, 104, 107 and 217 (paced) are excluded.
- Educational use only. No diagnostic claims.

## Suggested citations

Goldberger et al., Circulation 101(23), 2000 (PhysioNet); Moody and Mark, IEEE EMB Magazine 20(3), 2001 (MIT-BIH);
Moody, Muldrow and Mark, Computers in Cardiology 11, 1984 (Noise Stress Test Database);
Pan and Tompkins, IEEE Trans. Biomed. Eng. 32(3), 1985; Martinez et al., IEEE Trans. Biomed. Eng. 51(4), 2004;
Task Force of ESC and NASPE, Circulation 93(5), 1996 (HRV standards).

## Changes in this version (60 Hz run)
- Mains is now 60 Hz (the real line in MIT-BIH, measured at 59.99 Hz). The synthetic "pl" noise is a controlled extra tone at 60 Hz, added on top of the real one.
- tab11 (official NSTDB records) now scores 300 s .. 300 s + 2*durSec, because those records start with 5 clean minutes (the old version read only the clean part).
- tab05 now measures the causal chain against the zero-phase output, not against the raw record.
- tab17 (sampling rate) and tab18 (quantisation) are averaged over the first 6 records instead of record 100 only.
- New: tab15b / fig17b, SQI gating on the unmodified records (natural noise only). Windows with no BPM estimate are excluded from the error and counted.
- fig09 and fig10 now use the untouched record 101 (real wander, real 60 Hz line, no injected noise).
Not changed: SQI (tab15) is still the staged test, the oracle adaptive cancellers still use the noise record, and latency (142 ms) is still measured on record 100.
