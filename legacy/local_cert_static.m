function st = local_cert_static(cfg, P, M) %#ok<INUSL>
%LOCAL_CERT_STATIC  Dissipativity certificates of the lines, loads and
%   virtual resistors (they do not depend on J; Section 8.6, A5).
%
%   st = local_cert_static(cfg, P, M)
%
%   For each non-inverter subsystem: storage P (constant), supply rate
%   'line' / 'zshunt' / 'yshunt' of supply_matrix, margin delta, and the
%   smallest frequency budget mu it needs (the omega_com term of its
%   dq equations). A subsystem without states only needs M' Pi M >= 0.
%
%   OUTPUT  st{m}: .name .kind .subIdx .P .Pz .S .sysZ .mu .delta .deltaZ
%                  .epsLow .lamUp .verified .solveInfo

net = M.net;
lay = net.lay;
ops = lmi_options(cfg);
st  = {};
iL  = 0;
iS  = 0;
for k = 1:numel(lay.subs)
    s = lay.subs{k};
    switch s.kind
        case 'inv'
            continue
        case 'line'
            iL = iL + 1;
            m  = net.lines{iL};
        otherwise
            iS = iS + 1;
            m  = net.shunts{iS};
    end
    nx = size(m.A, 1);
    S  = state_scaling(m.A);
    if nx > 0
        Si   = diag(1 ./ diag(S));
        sysZ = struct('A', Si*m.A*S, 'B', Si*m.B, 'C', m.C*S, 'D', m.D);
    else
        Si   = [];
        sysZ = struct('A', m.A, 'B', m.B, 'C', m.C, 'D', m.D);
    end

    yalmip('clear');
    mu = sdpvar(1);
    Pi = supply_matrix(s.kind, mu, 0);
    if nx > 0
        Pz    = sdpvar(nx);
        delta = sdpvar(1);
        F = [lti_lmi(sysZ, Pz, Pi, delta), Pz >= cfg.lmi.epsP * eye(nx), ...
             delta >= cfg.lmi.deltaMin, mu >= 0];
    else
        F = [lti_lmi(sysZ, [], Pi, 0), mu >= 0];
    end
    dg   = optimize(F, mu, ops);
    info = check_solve(dg, F, cfg.check.tolSolve);

    c.name = s.name;
    c.kind = s.kind;
    c.subIdx = k;
    c.S = S;
    c.sysZ = sysZ;
    c.solveInfo = info;
    c.mu = value(mu);
    if nx > 0
        c.Pz = value(Pz);
        c.P  = Si' * c.Pz * Si;
        c.deltaZ = value(delta);
        c.delta  = c.deltaZ / max(diag(S))^2;
        ev = eig(c.P);
        c.epsLow = min(ev);
        c.lamUp  = max(ev);
        [~, L] = lti_lmi(sysZ, c.Pz, supply_matrix(s.kind, c.mu, 0), c.deltaZ);
    else
        c.Pz = [];  c.P = [];  c.deltaZ = Inf;  c.delta = Inf;
        c.epsLow = Inf;  c.lamUp = 0;
        [~, L] = lti_lmi(sysZ, [], supply_matrix(s.kind, c.mu, 0), 0);
    end
    worst = max(eig((L + L') / 2)) / max(1, norm(L, 'fro'));
    c.verified = info.ok && worst <= cfg.check.tolSolve;
    st{end + 1} = c; %#ok<AGROW>
    log_msg(cfg, '   local_cert_static(%s): mu %.3g, delta %.2g, verified %d', ...
            s.name, c.mu, c.delta, c.verified);
end
end
