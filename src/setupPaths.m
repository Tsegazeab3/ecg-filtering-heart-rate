function setupPaths()
% SETUPPATHS  Add src/ to the path (and load the signal package when running in Octave).
here = fileparts(mfilename('fullpath'));
addpath(here);
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    pkg load signal
end
end
