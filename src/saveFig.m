function saveFig(fig, outDir, name)
% SAVEFIG  Save a figure as PNG (150 dpi) and close it.
print(fig, fullfile(outDir, [name '.png']), '-dpng', '-r150');
close(fig);
end
