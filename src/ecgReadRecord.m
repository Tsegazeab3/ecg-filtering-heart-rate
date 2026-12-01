function [sig, fs, hdr] = ecgReadRecord(base)
% ECGREADRECORD  Read a PhysioNet WFDB record (formats 212 and 16), no WFDB toolbox needed.
%   [sig, fs, hdr] = ecgReadRecord('data/mitdb/100')
%   sig : nsamp x nsig matrix in physical units (mV for MIT-BIH / NSTDB)
%   fs  : sampling frequency in Hz
fid = fopen([base '.hea'], 'r');
if fid < 0, error('ecgReadRecord:noHeader', 'Cannot open %s.hea', base); end
lines = {};
while true
    l = fgetl(fid);
    if ~ischar(l), break; end
    l = strtrim(l);
    if isempty(l) || l(1) == '#', continue; end
    lines{end+1} = l; %#ok<AGROW>
end
fclose(fid);

t     = strsplit(lines{1});
nsig  = sscanf(t{2}, '%d', 1);
fs    = sscanf(t{3}, '%f', 1);
nsamp = sscanf(t{4}, '%d', 1);

gain = zeros(1, nsig); base0 = zeros(1, nsig); desc = cell(1, nsig);
fmt = 0; datName = '';
for k = 1:nsig
    tk = strsplit(lines{1+k});
    datName = tk{1};
    fmt     = sscanf(tk{2}, '%d', 1);
    gain(k) = sscanf(tk{3}, '%f', 1);
    tok = regexp(tk{3}, '\((-?\d+)\)', 'tokens');
    adcZero = 0;
    if numel(tk) >= 5, adcZero = sscanf(tk{5}, '%f', 1); end
    if ~isempty(tok), base0(k) = str2double(tok{1}{1}); else base0(k) = adcZero; end
    if gain(k) == 0, gain(k) = 200; end
    desc{k} = tk{end};
end

fid = fopen(fullfile(fileparts(base), datName), 'r');
if fid < 0, error('ecgReadRecord:noData', 'Cannot open data file %s', datName); end
switch fmt
    case 212
        if nsig ~= 2, error('ecgReadRecord:fmt', 'Format 212 reader expects 2 signals'); end
        b  = fread(fid, [3 Inf], 'uint8')';
        s1 = b(:,1) + mod(b(:,2), 16) * 256;
        s2 = b(:,3) + floor(b(:,2) / 16) * 256;
        raw = [s1 s2];
        raw(raw >= 2048) = raw(raw >= 2048) - 4096;
    case 16
        raw = fread(fid, [nsig Inf], 'int16')';
    otherwise
        fclose(fid);
        error('ecgReadRecord:fmt', 'Unsupported WFDB format %d', fmt);
end
fclose(fid);
if size(raw,1) > nsamp, raw = raw(1:nsamp, :); end
sig = zeros(size(raw));
for k = 1:nsig
    sig(:,k) = (raw(:,k) - base0(k)) / gain(k);
end
hdr = struct('nsig', nsig, 'fs', fs, 'nsamp', nsamp, 'gain', gain, 'baseline', base0, 'desc', {desc});
end
