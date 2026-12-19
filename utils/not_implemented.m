function out = not_implemented(cfg, name, placeholder)
%NOT_IMPLEMENTED  Stand-in for a module that is not written yet.
%
%   out = not_implemented(cfg, name, placeholder)
%
%   Dry run (cfg.dryRun = true): returns PLACEHOLDER, marked with
%   isPlaceholder = true, so the pipeline can run end to end.
%   Real run: stops with an error that names the missing module.
%
%   When you write a module, delete its call to not_implemented.

if cfg.dryRun
    log_msg(cfg, '   [dry run] %s is not written yet -> placeholder data', name);
    out = placeholder;
    out.isPlaceholder = true;
else
    error('GFM:notImplemented', ...
        '%s is not written yet. Write it, or set opts.dryRun = true to test the pipeline.', name);
end
end
