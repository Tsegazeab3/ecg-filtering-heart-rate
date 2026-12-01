function sos = ecgChainSOS(fs, o)
% ECGCHAINSOS  Cascade of biquads: baseline HP -> mains notch -> low-pass. Rows: [b0 b1 b2 a0 a1 a2].
%   o.hpFc (Hz, [] = off), o.notchF (Hz, [] = off), o.notchQ, o.lpFc (Hz, [] = off)
sos = zeros(0, 6);
if isfield(o,'hpFc') && ~isempty(o.hpFc)
    sos = [sos; butterSOS(2, o.hpFc, fs, 'high')];
end
if isfield(o,'notchF') && ~isempty(o.notchF) && o.notchF < fs/2
    [b, a] = notchCoef(o.notchF, fs, o.notchQ);
    sos = [sos; b a];
end
if isfield(o,'lpFc') && ~isempty(o.lpFc)
    sos = [sos; butterSOS(4, o.lpFc, fs, 'low')];
end
if isempty(sos), sos = [1 0 0 1 0 0]; end
end
