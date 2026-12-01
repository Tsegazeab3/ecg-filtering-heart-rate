function seedRNG(s)
% SEEDRNG  Seed rand/randn reproducibly in both MATLAB and Octave.
if exist('rng', 'file') || exist('rng', 'builtin')
    rng(s, 'twister');
else
    rand('twister', s); randn('twister', s); %#ok<RAND>
end
end
