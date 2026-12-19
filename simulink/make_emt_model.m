function mdl = make_emt_model(caseName, cvsPlusPort)
%MAKE_EMT_MODEL  One command to generate and open the Simulink EMT model.
%
%   make_emt_model             % example 2-inverter case
%   make_emt_model('2inv', 1)  % with the other source polarity
%
%   Solves the operating point with the MATLAB model, then builds
%   simulink/GFM_microgrid.slx from the same parameters and opens it.
%   Use it to look at the model or take the figure for the paper; the
%   automatic comparison runs in phase 0 with opts.useSimulink = true.

if nargin < 1 || isempty(caseName)
    caseName = '2inv';
end
if nargin < 2 || isempty(cvsPlusPort)
    cvsPlusPort = 2;
end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(root));

opts = struct('caseName', caseName, 'phases', 0, 'dryRun', false, 'forceRerun', false, ...
              'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(opts, root);
P   = feval(['params_' caseName]);
eq  = equilibrium(cfg, P);
mdl = build_GFM_microgrid(P, eq, struct('cvsPlusPort', cvsPlusPort, 'open', true, ...
                          'Tsim', cfg.emt.Tsim, 'maxStep', cfg.emt.maxStep, ...
                          'relTol', cfg.emt.relTol));
fprintf('Model %s built and saved in %s\n', mdl, fullfile(root, 'simulink'));
fprintf('Press Run, then double-click Scope_Frequency_Hz, Scope_P_pu, Scope_Q_pu or Scope_Vc_pu,\nor type plot_emt_results(out).\n');
end
