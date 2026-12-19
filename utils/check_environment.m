function env = check_environment(cfg)
%CHECK_ENVIRONMENT  List the toolboxes and solvers found, record their
%   versions (saved with every result), and stop if a tool needed by the
%   requested phases is missing (warning only in a dry run).
%
%   env = check_environment(cfg)

v = ver;
names = {v.Name};
has = @(n) any(strcmp(names, n));

env.control   = has('Control System Toolbox');
env.optim     = has('Optimization Toolbox');
env.globalopt = has('Global Optimization Toolbox');
env.simulink  = has('Simulink');
env.simscape  = has('Simscape Electrical');
env.yalmip    = exist('yalmip', 'file') > 0;
env.mosek     = exist('mosekopt', 'file') > 0;
env.sostools  = exist('sosprogram', 'file') > 0;
try
    env.casadi = ~isempty(which('casadi.MX'));
catch
    env.casadi = false;
end

% Versions, for reproducibility (not used for any decision)
env.versions = [{v.Name}; {v.Version}]';
env.yalmipVersion = '';
env.mosekVersion  = [];
if env.yalmip
    try
        env.yalmipVersion = yalmip('version');
    catch
    end
end
if env.mosek
    try
        [~, res] = mosekopt('version');
        env.mosekVersion = res.version;
    catch
    end
end

log_msg(cfg, 'MATLAB %s', version);
f = fieldnames(env);
for k = 1:numel(f)
    if islogical(env.(f{k}))
        log_msg(cfg, '  %-10s %s', f{k}, tf_text(env.(f{k}), 'found', 'missing'));
    end
end

% What the requested phases need
ph  = cfg.phases;
req = {};
if any(ph >= 0)
    req = [req, {'control', 'optim'}];       % fsolve in equilibrium.m
end
if any(ph >= 1 & ph <= 4)
    req = [req, {'yalmip', 'mosek'}];
end
if cfg.useSimulink && any(ph == 0 | ph == 5)
    req = [req, {'simulink', 'simscape'}];
end
req = unique(req, 'stable');
missing = req(~cellfun(@(n) env.(n), req));

if ~isempty(missing)
    txt = sprintf('Missing for the requested phases: %s', strjoin(missing, ', '));
    if cfg.dryRun
        log_msg(cfg, 'WARNING: %s (ignored in a dry run)', txt);
    else
        error('GFM:environment', '%s', txt);
    end
end
end
