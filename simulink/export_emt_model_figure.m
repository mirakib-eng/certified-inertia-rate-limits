function export_emt_model_figure()
%EXPORT_EMT_MODEL_FIGURE  Save pictures of the Simulink EMT model for the paper:
%   results/paper/fig_emt_model_top.(pdf|png)   network level
%   results/paper/fig_emt_model_inv1.(pdf|png)  inside inverter 1
root = fileparts(fileparts(mfilename('fullpath')));
mdl  = 'GFM_microgrid';
out  = fullfile(root, 'results', 'paper');
if ~exist(out, 'dir'), mkdir(out); end
load_system(fullfile(root, 'simulink', [mdl '.slx']));
sys = {mdl, 'fig_emt_model_top'};
inv = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'SubSystem');
k = find(contains(inv, 'INV1'), 1);
if ~isempty(k)
    sys(end + 1, :) = {inv{k}, 'fig_emt_model_inv1'};
end
for i = 1:size(sys, 1)
    print(['-s' sys{i, 1}], '-dpdf', fullfile(out, [sys{i, 2} '.pdf']));
    print(['-s' sys{i, 1}], '-dpng', '-r300', fullfile(out, [sys{i, 2} '.png']));
    fprintf('saved %s (.pdf, .png)\n', fullfile(out, sys{i, 2}));
end
close_system(mdl, 0);
end
