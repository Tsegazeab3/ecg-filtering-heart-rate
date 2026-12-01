function m = evalPeaks(det, ref, fs, tolSec)
% EVALPEAKS  Match detections to reference beats (one-to-one, within tolSec) and score.
%   m.TP/FP/FN, m.Se (sensitivity), m.PPV, m.F1, m.DER, m.jitterMs (mean, std of det-ref in ms)
det = det(:); ref = ref(:); tol = round(tolSec * fs);
used = false(size(ref)); TP = 0; err = zeros(0,1); isTP = false(size(det));
for i = 1:numel(det)
    if isempty(ref), break; end
    [d, j] = min(abs(ref - det(i)));
    if d <= tol && ~used(j)
        used(j) = true; TP = TP + 1; isTP(i) = true; err(end+1,1) = det(i) - ref(j); %#ok<AGROW>
    end
end
m.TP = TP; m.FP = numel(det) - TP; m.FN = numel(ref) - TP;
m.Se  = TP / max(1, TP + m.FN);
m.PPV = TP / max(1, TP + m.FP);
m.F1  = 2*m.Se*m.PPV / max(eps, m.Se + m.PPV);
m.DER = (m.FP + m.FN) / max(1, numel(ref));
if isempty(err), m.jitterMs = [NaN NaN]; else m.jitterMs = [mean(err) std(err)] / fs * 1000; end
m.isTP = isTP; m.refMatched = used;
end
