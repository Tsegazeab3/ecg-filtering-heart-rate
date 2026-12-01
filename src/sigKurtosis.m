function k = sigKurtosis(x)
x = x(:) - mean(x); k = mean(x.^4) / max(mean(x.^2)^2, eps);
end
