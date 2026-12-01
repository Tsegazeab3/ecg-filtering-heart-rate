function [e, W] = adaptiveCancel(d, R, mode, p1, p2)
% ADAPTIVECANCEL  Adaptive noise canceller. d = primary input, R = N x L reference vectors.
%   e(k) = d(k) - w'*R(k,:)'   (e is the cleaned output)
%   mode 'lms'  : p1 = mu
%   mode 'nlms' : p1 = mu (0..2), p2 = regulariser; use about L*var(reference) when the reference
%                 is bursty (a tiny regulariser lets the weights wander badly)
%   mode 'rls'  : p1 = forgetting factor lambda (e.g. 0.999), p2 = delta (init P = I/delta)
d = d(:); [N, L] = size(R); e = zeros(N, 1); w = zeros(L, 1); W = zeros(N, L);
switch mode
    case 'lms'
        for k = 1:N
            r = R(k, :)'; e(k) = d(k) - w' * r; w = w + 2*p1*e(k)*r; W(k,:) = w';
        end
    case 'nlms'
        if nargin < 5, p2 = 1e-6; end
        for k = 1:N
            r = R(k, :)'; e(k) = d(k) - w' * r; w = w + p1*e(k)*r / (p2 + r'*r); W(k,:) = w';
        end
    case 'rls'
        if nargin < 5, p2 = 0.01; end
        P = eye(L) / p2;
        for k = 1:N
            r = R(k, :)'; Pr = P * r; g = Pr / (p1 + r' * Pr);
            e(k) = d(k) - w' * r; w = w + g * e(k); P = (P - g * Pr') / p1; P = (P + P') / 2; W(k,:) = w';
        end
    otherwise
        error('adaptiveCancel:mode', 'unknown mode %s', mode);
end
end
