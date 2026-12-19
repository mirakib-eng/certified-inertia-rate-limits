function log_msg(cfg, fmt, varargin) %#ok<INUSL>
%LOG_MSG  Print one line to the screen (and to the log file through diary).
%
%   log_msg(cfg, fmt, ...)   uses the same format rules as fprintf.

if isfield(cfg, 'quiet') && cfg.quiet
    return
end
fprintf([fmt '\n'], varargin{:});
end
