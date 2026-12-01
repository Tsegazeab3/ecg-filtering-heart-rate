function [b, a] = designBaseline(method, fc, fs)
% DESIGNBASELINE  High-pass for baseline-wander removal: 'butter' (order 2), 'ellip' (order 2), 'fir' (Kaiser).
Wn = fc / (fs/2);
switch method
    case 'butter'
        [b, a] = butter(2, Wn, 'high');
    case 'ellip'
        [b, a] = ellip(2, 0.5, 40, Wn, 'high');
    case 'fir'
        N = 2 * round(fs / fc);                       % even order, about 2 periods of fc
        b = fir1(N, Wn, 'high', kaiser(N+1, 5)); a = 1;
    otherwise
        error('designBaseline:method', 'unknown method %s', method);
end
end
