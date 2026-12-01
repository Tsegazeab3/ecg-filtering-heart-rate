function [samp, code] = ecgReadAnn(file)
% ECGREADANN  Read a WFDB annotation file (e.g. 'data/mitdb/100.atr').
%   samp : annotation sample positions (1-based MATLAB indices)
%   code : numeric WFDB annotation codes (1 = normal beat, 5 = PVC, ...)
fid = fopen(file, 'r');
if fid < 0, error('ecgReadAnn:open', 'Cannot open %s', file); end
b = fread(fid, Inf, 'uint8'); fclose(fid);
if mod(numel(b), 2), b(end+1) = 0; end
w = b(1:2:end) + 256 * b(2:2:end);       % 16-bit little-endian words
nw = numel(w); i = 1; t = 0;
samp = zeros(0,1); code = zeros(0,1);
while i <= nw
    wi = w(i);
    if wi == 0, break; end               % end-of-file marker
    c = floor(wi / 1024); d = mod(wi, 1024);
    if c == 59                           % SKIP: 32-bit time increment follows
        if i+2 > nw, break; end
        t = t + w(i+1) * 65536 + w(i+2);
        i = i + 3;
    elseif c == 60 || c == 61 || c == 62 % NUM, SUB, CHN: attributes only
        i = i + 1;
    elseif c == 63                       % AUX: d bytes of text follow
        i = i + 1 + ceil(d / 2);
    else
        t = t + d;
        samp(end+1,1) = t + 1; %#ok<AGROW>
        code(end+1,1) = c;     %#ok<AGROW>
        i = i + 1;
    end
end
end
