function [pass, msg] = gate_G1(cfg, P, R) %#ok<INUSL>
%GATE_G1  Gate G1 (end of W3): destabilising J trajectories exist inside
%   a frozen-stable box that is certified AND independently verified.
%
%   Requires
%     box.certified        SOS program solved (check_solve ok)
%     box.unseenMaxRe < 0  independent eig check on unseen points
%     a destabilising trajectory: attack search or Floquet map

box  = R.phase1.box;
a    = R.phase1.attack;
floq = R.phase1.floq;

if ~box.certified
    pass = false;
    msg  = 'the frozen-stable box C is not certified (solver status or residual check failed)';
    return
end
if ~(box.unseenMaxRe < 0)
    pass = false;
    msg  = sprintf(['the SOS box certificate is contradicted by the independent eig ' ...
                    'check (max real part %.3g on unseen points)'], box.unseenMaxRe);
    return
end

pass = any(a.destabFound(:)) || floq.anyUnstable;
if pass
    msg = sprintf(['destabilising J trajectories found (attack search: %s, Floquet: %s); ' ...
                   'gamma_crit = %s'], tf_text(any(a.destabFound(:)), 'yes', 'no'), ...
                   tf_text(floq.anyUnstable, 'yes', 'no'), mat2str(a.gammaCrit, 3));
else
    msg = 'no destabilising trajectory found inside the certified box after the full search';
end
end
