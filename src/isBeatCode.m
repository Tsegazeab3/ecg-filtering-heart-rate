function tf = isBeatCode(code)
% ISBEATCODE  True for WFDB annotation codes that mark a heartbeat.
beats = [1:13 34 35 37 38 41];
tf = ismember(code, beats);
end
