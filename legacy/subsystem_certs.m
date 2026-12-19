function C = subsystem_certs(M, p2)
%SUBSYSTEM_CERTS  Certificates of all subsystems, in network order.
%
%   C = subsystem_certs(M, p2)     M = phase-0 result, p2 = phase-2 result
%
%   C{k} for subsystem k of M.net.lay.subs (inverters, lines, shunts), with
%     .kind .name .ix (state indices) .isInv
%     .P(J)  storage in physical coordinates: inverters P0 + J*P1, others P
%     .mu .nu .delta (physical) .deltaZ (scaled) .kappa
%     .S .sysZ .Pz0 .Pz1 (.Pz) scaled data for re-solving in Phase 4
%     .Jbox (inverters)

lay = M.net.lay;
C   = cell(1, numel(lay.subs));
for k = 1:numel(lay.subs)
    s = lay.subs{k};
    if strcmp(s.kind, 'inv')
        c = p2.local{s.idx};
        c.isInv = true;
    else
        c = [];
        for m = 1:numel(p2.static)
            if p2.static{m}.subIdx == k
                c = p2.static{m};
            end
        end
        if isempty(c)
            error('GFM:certs', 'No certificate for subsystem %s.', s.name);
        end
        c.isInv = false;
    end
    c.kind = s.kind;
    c.name = s.name;
    c.ix   = s.ix;
    C{k}   = c;
end
end
