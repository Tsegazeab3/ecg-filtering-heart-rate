function fig = newFig(cfg, w, h)
% NEWFIG  Create a figure that is invisible unless cfg.showFigs is true.
if nargin < 2, w = 900; h = 600; end
if cfg.showFigs, vis = 'on'; else, vis = 'off'; end
fig = figure('Visible', vis, 'Position', [50 50 w h], 'Color', 'w');
end
