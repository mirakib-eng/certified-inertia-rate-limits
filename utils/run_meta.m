function meta = run_meta(cfg, P, upstream, elapsed)
%RUN_META  Record of how a phase result was produced (reproducibility, C6).
%
%   meta = run_meta(cfg, P, upstream, elapsed)
%
%   Saved with every phase: parameters, numerical settings (solver options,
%   SOS degrees, seeds), the run IDs of the earlier phases used, MATLAB,
%   toolbox and solver versions, and the git commit (with a flag if the
%   code had uncommitted changes).

[~, uid] = fileparts(tempname);    % unique ID without touching the RNG
meta.runId     = [char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) '_' uid];
meta.date      = char(datetime('now'));
meta.matlab    = version;
meta.computer  = computer;
meta.caseName  = cfg.caseName;
meta.dryRun    = cfg.dryRun;
meta.continueAfterFail = cfg.continueAfterFail;
meta.elapsed_s = elapsed;
meta.P         = P;
meta.settings  = settings_signature(cfg);
meta.upstream  = upstream;
if isfield(cfg, 'env')
    meta.env = cfg.env;            % toolbox, YALMIP and MOSEK versions
else
    meta.env = struct();
end
[meta.git, meta.gitDirty] = git_state(cfg.root);
end

function [commit, dirty] = git_state(root)
% Short commit hash, and true if there are uncommitted changes.
[s1, out1] = system(sprintf('git -C "%s" rev-parse --short HEAD', root));
if s1 == 0
    commit = strtrim(out1);
    [s2, out2] = system(sprintf('git -C "%s" status --porcelain', root));
    dirty = (s2 == 0) && ~isempty(strtrim(out2));
else
    commit = 'not under git';
    dirty  = true;
end
end
