function out = joint_certs(cfg, P, M, p1)
%JOINT_CERTS  Stage-1 certificates of ALL subsystems with coupled supply
%   rates (Theorem 1 for every inverter + line/load dissipativity +
%   coupling condition (4)), in one SDP per bisection step.
%
%   out = joint_certs(cfg, P, M, p1)
%
%   WHY JOINT: with the pure power-balance supply rate (supply_matrix) the
%   inverters are NOT passive - the output impedance is not positive real
%   (a droop/VSM unit acts like a constant-power source at low frequency
%   when the frequency reference is fixed). So each subsystem s gets a
%   FREE supply matrix Pi_s (the affine family Pi_i0 + sum theta Pi_ir of
%   Section 8.7 spanning all symmetric matrices), chosen together with
%   the coupling condition  N' T' blkdiag(Pi_s) T N <= 0.
%   The certificates remain local: inverter i keeps (P_i(J), Pi_i, gamma_i).
%   The computation is done once, offline.
%
%   For a given t, the rates are gamma_i = t * gammaReq_i:
%     inverters   rate_lmi_J, storage P_i(J) = P0 + J*P1, margins delta, kappa
%     lines/loads lti_lmi, storage P_s, margin delta
%     coupling    N'T'Pi_tot T N <= 0
%   Bisection on t; every step is an LMI feasibility problem.
%   Independent checks: rate_lmi_check at unseen J, eig of every static
%   inequality, eig of the coupling matrix, all with the returned numbers.
%
%   OUTPUT
%     out.local{i}   .P0 .P1 .Pi .delta .kappa .epsLow .lamUp .ell1 .gammaCert
%                    .Jbox .S .sysZ .Pz0 .Pz1 .kmask .name .isRef .verified ...
%     out.static{m}  .P .Pi .delta .verified .subIdx .name .kind ...
%     out.t          t* (gammaCert_i = t* gammaReq_i)
%     out.couplingMaxEig, out.solveInfo, out.history

net  = M.net;
lay  = net.lay;
nInv = P.nInv;
req  = P.gammaReq(:)';
ops  = lmi_options(cfg);
nS   = numel(lay.subs);

% ---- Scaled port models of every subsystem ----
sub = cell(1, nS);
iL = 0;
iS = 0;
for k = 1:nS
    s = lay.subs{k};
    d = struct('kind', s.kind, 'name', s.name, 'ix', s.ix, 'nz', s.nu + s.ny);
    switch s.kind
        case 'inv'
            mdl = net.inv{s.idx};
            S   = state_scaling(mdl.A0 + mdl.Aq / P.inv(s.idx).J0);
            Si  = diag(1 ./ diag(S));
            d.sysZ = struct('A0', Si*mdl.A0*S, 'Aq', Si*mdl.Aq*S, 'B0', Si*mdl.B0, ...
                            'Bq', Si*mdl.Bq, 'C', mdl.C*S, 'D', mdl.D);
            d.Jbox = p1.box.Jbox(s.idx, :);
            d.idx  = s.idx;
            d.isRef = s.isRef;
            d.Edz  = Si * M.eq.Ed(s.ix);
        case 'line'
            iL = iL + 1;
            m  = net.lines{iL};
        otherwise
            iS = iS + 1;
            m  = net.shunts{iS};
    end
    if ~strcmp(s.kind, 'inv')
        S = state_scaling(m.A);
        if isempty(S)
            d.sysZ = struct('A', m.A, 'B', m.B, 'C', m.C, 'D', m.D);
        else
            Si = diag(1 ./ diag(S));
            d.sysZ = struct('A', Si*m.A*S, 'B', Si*m.B, 'C', m.C*S, 'D', m.D);
        end
    end
    d.S = S;
    sub{k} = d;
end
kmask = [1; 1; 0];

% ---- Bisection on t ----
hist = zeros(0, 2);
tMax = cfg.sos.gammaBisect(2) / max(req);
[ok0, best] = solve_at(0);
tStar = 0;
if ok0
    [okH, solH] = solve_at(tMax);
    if okH
        tStar = tMax;
        best = solH;
    else
        lo = 0;
        hi = tMax;
        while (hi - lo) > cfg.sos.gammaBisect(3) * max(hi, 1e-6)
            mid = (lo + hi) / 2;
            [okm, solm] = solve_at(mid);
            if okm
                lo = mid;
                best = solm;
            else
                hi = mid;
            end
        end
        tStar = lo;
    end
else
    log_msg(cfg, '   joint_certs: no certificate even for frozen J (%s).', best.info.text);
end

% ---- Pack results and independent checks ----
rs = RandStream('mt19937ar', 'Seed', 11);
out.t = tStar;
out.history = hist;
out.solveInfo = best.info;
out.local  = cell(1, nInv);
out.static = {};
blocks = cell(1, nS);
for k = 1:nS
    d = sub{k};
    if ok0
        Pi = best.Pi{k};
    else
        Pi = zeros(d.nz);
    end
    blocks{k} = Pi;
    if strcmp(d.kind, 'inv')
        g = tStar * req(d.idx);
        c = struct('name', d.name, 'isRef', d.isRef, 'Jbox', d.Jbox, 'S', d.S, 'sysZ', d.sysZ, ...
                   'kmask', kmask, 'Pi', Pi, 'gammaCert', g, 'solveInfo', best.info);
        if ok0
            Si = diag(1 ./ diag(d.S));
            c.Pz0 = best.Pz0{k};  c.Pz1 = best.Pz1{k};
            c.P0  = Si' * c.Pz0 * Si;  c.P1 = Si' * c.Pz1 * Si;
            c.deltaZ = best.delta(k);
            c.delta  = c.deltaZ / max(diag(d.S))^2;
            c.kappa  = best.kappa(k);
            ev = [eig(c.P0 + d.Jbox(1)*c.P1); eig(c.P0 + d.Jbox(2)*c.P1)];
            c.epsLow = min(ev);
            c.lamUp  = max(ev);
            c.ell1   = max(d.Edz' * (c.Pz0 + d.Jbox(1)*c.Pz1) * d.Edz, ...
                           d.Edz' * (c.Pz0 + d.Jbox(2)*c.Pz1) * d.Edz);
            c.worstCheck = rate_lmi_check(d.sysZ, d.Jbox, c.Pz0, c.Pz1, g, Pi, c.deltaZ, ...
                                          c.kappa, kmask, cfg.sos.nUnseen, rs);
            c.verified = best.info.ok && c.worstCheck <= cfg.check.tolSolve;
        else
            n = numel(d.ix);
            [c.Pz0, c.Pz1, c.P0, c.P1] = deal(zeros(n));
            [c.deltaZ, c.delta, c.kappa, c.epsLow, c.lamUp, c.ell1, c.worstCheck] = deal(NaN);
            c.verified = false;
        end
        c.mu = NaN;  c.nu = NaN;           % (power-balance weights: see out.passivity)
        out.local{d.idx} = c;
    else
        c = struct('name', d.name, 'kind', d.kind, 'subIdx', k, 'S', d.S, 'sysZ', d.sysZ, ...
                   'Pi', Pi, 'solveInfo', best.info, 'mu', NaN);
        if ok0 && ~isempty(d.S)
            Si = diag(1 ./ diag(d.S));
            c.Pz = best.Pz{k};
            c.P  = Si' * c.Pz * Si;
            c.deltaZ = best.delta(k);
            c.delta  = c.deltaZ / max(diag(d.S))^2;
            ev = eig(c.P);
            c.epsLow = min(ev);  c.lamUp = max(ev);
        else
            c.Pz = [];  c.P = [];  c.deltaZ = Inf;  c.delta = Inf;  c.epsLow = Inf;  c.lamUp = 0;
            if ~ok0 && ~isempty(d.S)
                c.P = zeros(numel(d.ix));
                c.delta = NaN;
            end
        end
        if ok0
            if isempty(c.Pz)
                [~, L] = lti_lmi(d.sysZ, [], Pi, 0);
            else
                [~, L] = lti_lmi(d.sysZ, c.Pz, Pi, c.deltaZ);
            end
            c.worstCheck = max(eig((L + L') / 2)) / max(1, norm(L, 'fro'));
        else
            c.worstCheck = Inf;
        end
        c.verified = ok0 && best.info.ok && c.worstCheck <= cfg.check.tolSolve;
        out.static{end + 1} = c;
    end
end
Q = net.N' * net.T' * blkdiag(blocks{:}) * net.T * net.N;
out.couplingMaxEig = max(eig((Q + Q') / 2)) / max(1, norm(Q, 'fro'));
log_msg(cfg, ['   joint_certs: t* = %.3g -> certified |dJ/dt| %s s/s; coupling max eig %.1e; ' ...
              'all verified %d'], tStar, mat2str(tStar * req, 3), out.couplingMaxEig, ...
        all(cellfun(@(c) c.verified, out.local)) && all(cellfun(@(c) c.verified, out.static)));

    % ---------------------------------------------------------------------
    function [ok, sol] = solve_at(t)
        yalmip('clear');
        F = [];
        PiV = cell(1, nS);
        Pz0 = cell(1, nS);  Pz1 = cell(1, nS);  Pz = cell(1, nS);
        dl  = sdpvar(1, nS);
        kp  = sdpvar(1, nS);
        for kk = 1:nS
            dd = sub{kk};
            PiV{kk} = sdpvar(dd.nz);
            if strcmp(dd.kind, 'inv')
                n = numel(dd.ix);
                Pz0{kk} = sdpvar(n);
                Pz1{kk} = sdpvar(n);
                F = [F, rate_lmi_J(dd.sysZ, dd.Jbox, Pz0{kk}, Pz1{kk}, t * req(dd.idx), PiV{kk}, ...
                                   dl(kk), kp(kk), kmask), ...
                     Pz0{kk} + dd.Jbox(1) * Pz1{kk} >= cfg.lmi.epsP * eye(n), ...
                     Pz0{kk} + dd.Jbox(2) * Pz1{kk} >= cfg.lmi.epsP * eye(n), ...
                     dl(kk) >= cfg.lmi.deltaMin, kp(kk) >= 0]; %#ok<AGROW>
            elseif isempty(dd.S)
                F = [F, lti_lmi(dd.sysZ, [], PiV{kk}, 0)]; %#ok<AGROW>
            else
                n = numel(dd.ix);
                Pz{kk} = sdpvar(n);
                F = [F, lti_lmi(dd.sysZ, Pz{kk}, PiV{kk}, dl(kk)), ...
                     Pz{kk} >= cfg.lmi.epsP * eye(n), dl(kk) >= cfg.lmi.deltaMin]; %#ok<AGROW>
            end
        end
        Qc = net.N' * net.T' * blkdiag(PiV{:}) * net.T * net.N;
        F  = [F, -Qc >= 0];
        dg = optimize(F, [], ops);
        info = check_solve(dg, F, cfg.check.tolSolve);
        ok = info.ok;
        hist(end + 1, :) = [t, ok];
        sol.info = info;
        if ok
            sol.Pi  = cellfun(@value, PiV, 'UniformOutput', false);
            sol.Pz0 = cellfun(@vval, Pz0, 'UniformOutput', false);
            sol.Pz1 = cellfun(@vval, Pz1, 'UniformOutput', false);
            sol.Pz  = cellfun(@vval, Pz, 'UniformOutput', false);
            sol.delta = value(dl);
            sol.kappa = value(kp);
        end
    end
end

function v = vval(x)
if isempty(x)
    v = [];
else
    v = value(x);
end
end
