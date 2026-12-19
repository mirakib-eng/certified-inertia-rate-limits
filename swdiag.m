% swdiag: build a short switching model and print how the power stage is wired
cd(fileparts(mfilename('fullpath')));
addpath('config', 'model', 'utils', 'simulink', 'paper', 'phase5');
clc;
P  = params_2inv();
L0 = load(fullfile('results', '2inv', 'phase0.mat'), 'S');
o  = struct('name', 'GFM_swdiag', 'Tsim', 0.05, 'save', true, 'scopes', false, 'tidy', false, ...
            'folder', fullfile(pwd, 'simulink'), 'discrete', true, 'Ts', 1e-6, 'logDecimation', 50, ...
            'switching', true, 'Vdc', 800, 'logWaveforms', true, 'wfDecimation', 5);
mdl = build_GFM_microgrid(P, L0.S.eq, o);
blks = {'INV1_bridge', 'INV1_Vdc1', 'INV1_Vdc2', 'INV1_pwm', 'INV1_VI_filter'};
for k = 1:numel(blks)
    b  = [mdl '/' blks{k}];
    ph = get_param(b, 'PortHandles');
    fprintf('\n== %s: Inport %d, LConn %d, RConn %d\n', blks{k}, numel(ph.Inport), numel(ph.LConn), numel(ph.RConn));
    pc = get_param(b, 'PortConnectivity');
    for j = 1:numel(pc)
        dst = '';
        if ~isempty(pc(j).DstBlock)
            dst = strjoin(cellstr(get_param(pc(j).DstBlock, 'Name'))', ', ');
        end
        src = '';
        if ~isempty(pc(j).SrcBlock) && all(pc(j).SrcBlock > 0)
            src = strjoin(cellstr(get_param(pc(j).SrcBlock, 'Name'))', ', ');
        end
        fprintf('   port %-4s  src: %-25s dst: %s\n', pc(j).Type, src, dst);
    end
end
b = [mdl '/INV1_bridge'];
dp = fieldnames(get_param(b, 'DialogParameters'));
fprintf('\nBridge parameters:\n');
for k = 1:numel(dp)
    try
        v = get_param(b, dp{k});
        if ischar(v)
            fprintf('   %s = %s\n', dp{k}, v);
        end
    catch
    end
end
add_block('simulink/Sinks/To Workspace', [mdl '/dbg_g'], 'VariableName', 'dbg_g', 'SaveFormat', 'Array');
add_line(mdl, 'INV1_pwm/1', 'dbg_g/1');
add_block('simulink/Sinks/To Workspace', [mdl '/dbg_vm'], 'VariableName', 'dbg_vm', 'SaveFormat', 'Array');
add_line(mdl, 'INV1_delay/1', 'dbg_vm/1');
so = sim(mdl, 'CaptureErrors', 'on');
g = so.get('dbg_g'); vm = so.get('dbg_vm'); g = squeeze(g); if size(g, 1) == 6, g = g.'; end
fprintf('gates: size %s, mean of each column %s\n', mat2str(size(g)), mat2str(mean(g, 1), 3));
fprintf('vm_abc after delay: max |vm| %.1f V\n', max(abs(vm(:))));
fprintf('\nsim error: %s\n', so.ErrorMessage);
ts = so.get('wf1');
d = squeeze(ts.Data); if size(d, 1) ~= numel(ts.Time), d = d.'; end
fprintf('max |v_c| %.1f V, max |i_f| %.2f A, max |i_o| %.2f A (expected about 311 V, 20 A)\n', ...
        max(max(abs(d(:, 1:3)))), max(max(abs(d(:, 4:6)))), max(max(abs(d(:, 7:9)))));
