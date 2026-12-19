function save_figure(cfg, fig, name)
%SAVE_FIGURE  Save a figure as vector PDF and .fig in results/<case>/figures.
%
%   save_figure(cfg, fig, 'R4_floquet_map')

d = fullfile(cfg.resultsDir, 'figures');
if ~exist(d, 'dir')
    mkdir(d);
end
exportgraphics(fig, fullfile(d, [name '.pdf']), 'ContentType', 'vector');
savefig(fig, fullfile(d, [name '.fig']));
end
