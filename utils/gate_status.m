function [status, reason] = gate_status(pass, isPlaceholder, upstreamStatus)
%GATE_STATUS  Turn a gate check into PASS, FAIL or NOT_EVALUATED.
%
%   [status, reason] = gate_status(pass, isPlaceholder, upstreamStatus)
%
%   pass            result of the gate function on this phase's data
%   isPlaceholder   true if any part of the phase is placeholder data
%   upstreamStatus  cell array with the status of every earlier phase
%
%   Placeholder data, or data built on an earlier phase that did not
%   PASS, is never a success: it is NOT_EVALUATED.

if isPlaceholder
    status = 'NOT_EVALUATED';
    reason = 'placeholder data (module not written yet)';
elseif any(~strcmp(upstreamStatus, 'PASS'))
    status = 'NOT_EVALUATED';
    reason = 'an earlier phase did not pass its gate';
elseif pass
    status = 'PASS';
    reason = '';
else
    status = 'FAIL';
    reason = 'gate condition not met';
end
end
