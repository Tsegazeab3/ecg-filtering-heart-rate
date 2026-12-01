function m = meanOmitNaN(v)
% MEANOMITNAN  Mean ignoring NaN (portable replacement for nanmean).
v = v(~isnan(v)); if isempty(v), m = NaN; else, m = mean(v); end
end
