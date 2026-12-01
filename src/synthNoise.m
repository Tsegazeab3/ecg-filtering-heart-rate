function nz = synthNoise(type, n, fs, seed)
% SYNTHNOISE  Synthetic stand-ins for NSTDB noise: 'bw' baseline wander, 'em' electrode motion, 'ma' muscle.
seedRNG(seed); t = (0:n-1)' / fs;
switch type
    case 'bw'
        f = [0.05 0.12 0.2 0.33 0.45]; nz = zeros(n,1);
        for k = 1:numel(f), nz = nz + (0.5+rand) * sin(2*pi*f(k)*t + 2*pi*rand); end
    case 'ma'
        [b, a] = butter(4, 20/(fs/2), 'high'); nz = filter(b, a, randn(n,1));
    case 'em'
        nz = zeros(n,1); k = 1;
        while k < n
            k = k + round(-log(rand) * 4 * fs);          % mean one event every 4 s
            if k >= n, break; end
            len = min(n-k+1, round(1.5*fs)); e = (0:len-1)' / fs;
            nz(k:k+len-1) = nz(k:k+len-1) + sign(randn) * (1+rand) * exp(-e/0.4) .* cos(2*pi*3*e);
        end
        [b, a] = butter(2, 15/(fs/2)); nz = filter(b, a, nz);
    otherwise
        error('synthNoise:type', 'unknown type %s', type);
end
nz = (nz - mean(nz)) / std(nz);
end
