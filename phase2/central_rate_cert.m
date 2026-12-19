function cert = central_rate_cert(cfg, P, M, Jb, mode, arg)
%CENTRAL_RATE_CERT  Centralised rate-dependent certificate of the whole
%   network (Theorem 1/2 with ONE network-wide storage; Section 8.7,
%   fallback of Table 16).
%
%   cert = central_rate_cert(cfg, P, M, Jb, 'max_t')         gamma_i = t*gammaReq_i, largest t
%   cert = central_rate_cert(cfg, P, M, Jb, 'equal')         gamma_i = g (same for all), largest g
%   cert = central_rate_cert(cfg, P, M, Jb, 'fixed', gamma)  given gamma (1 x nInv), largest margin
%
%   Jb   nInv x 2 certified box (phase 1)
%
%   WHY CENTRALISED: decentral_test shows that no block-diagonal
%   (per-inverter) storage exists for this model, not even for frozen J,
%   so the per-subsystem certificate of Theorem 2 cannot be built. One
%   network storage is designed instead; the resulting budgets gamma_i
%   are still enforced locally by each inverter's screening module.
%
%   CONDITION (scaled coordinates x = S z), storage affine in J
%       P(J) = P0 + sum_i J_i P_i      (kinetic-energy form; recovers [16])
%       A(J) = A0 + sum_i Aq_i / J_i   (closed network, phase 0)
%   for every J on a grid of the box, every rate vertex v_i = +-gamma_i and
%   every damping corner (d_vertices; A is affine in D, P(J) does not
%   depend on D, so D may switch arbitrarily inside its box):
%       He(P(J) A(J)) + sum_i v_i P_i + delta I <= 0
%   and P(J) >= I at the box corners (so on the whole box, P affine in J).
%   The grid (cfg.central.nGrid per inverter, corners included) is checked
%   afterwards on cfg.central.nUnseen random unseen points; a rigorous
%   continuous-J bound is not claimed (state this in the paper).
%   'max_t'/'equal': bisection, each step an LMI feasibility problem.
%   'fixed': maximise delta with I <= P(J) <= condMax*I at the corners,
%   then re-solve with delta = cfg.central.marginFrac * that maximum, so
%   that the certificate also holds between the grid points (the margin
%   used by Corollary 2 and the region Omega).
%
%   OUTPUT (physical coordinates unless marked Z)
%     cert.t, cert.gamma      certified scale and rates |dJ_i/dt| <= gamma_i [s/s]
%     cert.P0, cert.Pk{i}     storage, P(J) = P0 + sum J_i Pk{i}   (cert_storage)
%     cert.delta (.deltaZ)    state margin
%     cert.epsLow, .lamUp     min / max eigenvalue of P(J) over the box
%     cert.Jbox, .S, .A0z, .Aqz, .Pz0, .Pzk   scaled data for re-checks
%     cert.verified           solver check AND unseen-point check passed
%     cert.worstCheck         largest relative eigenvalue on unseen points
%     cert.history            [t, feasible] of every bisection step
%     cert.tGrid              largest t feasible on the grid; cert.t is the
%                             largest bisection t whose solution also passes
%                             the unseen-point check (can be smaller)
%     cert.solveInfo          last check_solve, grid size, time per solve

if nargin < 6
    arg = [];
end
net  = M.net;
nInv = P.nInv;
J0   = [P.inv.J0];
switch mode
    case 'max_t'
        w = P.gammaReq(:)';
    case 'equal'
        w = ones(1, nInv);
    case 'fixed'
        w = arg(:)';
    otherwise
        error('GFM:central', 'Unknown mode %s.', mode);
end

% ---- Scaling (balance the nominal network matrix) ----
Anom = net.Anet0;
for i = 1:nInv
    Anom = Anom + net.Anetq{i} / J0(i);
end
S   = state_scaling(Anom);
Si  = diag(1 ./ diag(S));
A0  = Si * net.Anet0 * S;
Aq  = cellfun(@(X) Si * X * S, net.Anetq, 'UniformOutput', false);
n   = size(A0, 1);
DV  = d_vertices(cfg, P);          % damping corners: P(J) must work for all of them
AqV = cell(1, size(DV, 1));
for v = 1:size(DV, 1)
    AqV{v} = cellfun(@(X) Si * X * S, net_Aq(net, DV(v, :)), 'UniformOutput', false);
end
ds = damping_sproc(cfg, P, net, S);   % 4+ inverters: one LMI for all dampings
ops = lmi_options(cfg);
% 6 or more inverters (review S16): the 2^n corner LMIs on P(J) ran MOSEK
% out of memory (MSK_RES_ERR_SPACE, 107 states, 77 grid points). There,
% P_i >= 0 on its block and P0 + sum Jmin_i P_i >= I (resp. P0 + sum Jmax_i
% P_i <= condMax I) are imposed instead: sufficient for the box, one LMI.
lightCorners = nInv >= 6;
if lightCorners && strcmpi(cfg.solver.name, 'mosek')
    ops.mosek.MSK_IPAR_NUM_THREADS = 2;        % less memory in the factorisation
end
Eblk = cell(1, nInv);
for i = 1:nInv
    ix = net.lay.subs{i}.ix;
    Eblk{i} = zeros(numel(ix), size(net.Anet0, 1));
    Eblk{i}(:, ix) = eye(numel(ix));
end

% ---- Grid of J and rate vertices ----
[~, pts] = cert_grid(cfg, Jb);
sg  = 2 * (dec2bin(0:2^nInv - 1) - '0') - 1;     % sign vertices, 2^nInv x nInv
crn = zeros(2^nInv, nInv);                       % box corners
for v = 1:2^nInv
    crn(v, :) = Jb(sub2ind(size(Jb), 1:nInv, 1 + (sg(v, :) > 0)));
end

hist   = zeros(0, 2);
tSolve = [];
feas   = {};          % every feasible bisection solution {t, sol}

% ---- Solve ----
if strcmp(mode, 'fixed')
    t = 1;
    [ok, best] = solve_at(1, true, []);
    if ok
        % Maximising delta pushes the LMI to its limit AT the grid points,
        % so it can fail just between them. Keep only a fraction of the
        % largest margin and re-solve: the slack covers the off-grid points.
        dMax = best.delta;
        [ok2, sol2] = solve_at(1, true, cfg.central.marginFrac * dMax);
        if ok2
            best = sol2;
        end
        best.deltaMaxOnGrid = dMax;
    else
        t = 0;
    end
else
    lo = 0;
    hi = cfg.central.tMax / max(w);
    [ok, best] = solve_at(0, false, []);
    t = 0;
    if ok
        [okH, solH] = solve_at(hi, false, []);
        if okH
            lo = hi;
            best = solH;
        else
            while (hi - lo) > cfg.central.relTol * hi
                mid = (lo + hi) / 2;
                [okm, solm] = solve_at(mid, false, []);
                if okm
                    lo = mid;
                    best = solm;
                else
                    hi = mid;
                end
            end
        end
        t = lo;
    else
        log_msg(cfg, '   central_rate_cert(%s): not even frozen J is certified (%s).', ...
                mode, best.info.text);
    end
end

% ---- Pack (physical coordinates) and independent check ----
% The largest grid-feasible t sits on the edge of feasibility, so the LMI
% can fail just between grid points. Every feasible solution of the
% bisection is kept; the largest t whose solution passes the independent
% unseen-point check is reported (cert.tGrid = largest grid-feasible t).
rs = RandStream('mt19937ar', 'Seed', 6);
nU = cfg.central.nUnseen;
if nInv >= 6
    nU = min(nU, 300);                   % review S16: cost of the sampled check
end
Ju = Jb(:, 1)' + rand(rs, nU, nInv) .* (Jb(:, 2) - Jb(:, 1))';
if strcmp(mode, 'fixed') || ~ok
    cand = {struct('t', t, 'sol', best)};
else
    tf  = cellfun(@(c) c.t, feas);
    [~, order] = sort(tf, 'descend');
    cand = feas(order);
end
tGrid = t;
for kc = 1:numel(cand)
    cert = pack(cand{kc}.sol, cand{kc}.t, ok);
    if cert.verified
        break
    end
    if kc < numel(cand)
        log_msg(cfg, '   central_rate_cert(%s): t = %.3g fails between grid points (%.1e), trying t = %.3g', ...
                mode, cert.t, cert.worstCheck, cand{kc + 1}.t);
    end
end
cert.tGrid = tGrid;
log_msg(cfg, ['   central_rate_cert(%s): t = %.3g -> |dJ/dt| <= %s s/s; delta %.2e; ' ...
              'grid %d pts, unseen check %.2e, verified %d'], mode, cert.t, ...
        mat2str(cert.gamma, 3), cert.delta, size(pts, 1), cert.worstCheck, cert.verified);

    % ---------------------------------------------------------------------
    function c = pack(sol, tt, okSol)
        c.mode   = mode;
        c.t      = tt;
        c.gamma  = tt * w;
        c.Jbox   = Jb;
        c.S      = S;
        c.A0z    = A0;
        c.Aqz    = Aq;
        c.AqzV   = AqV;
        c.Dvertices = DV;
        c.history = hist;
        c.solveInfo = sol.info;
        c.solveInfo.gridPoints = size(pts, 1);
        c.solveInfo.timePerSolve = mean(tSolve);
        c.solveInfo.nStates = n;
        if okSol
            c.Pz0 = sol.Pz0;
            c.Pzk = sol.Pzk;
            c.deltaZ = sol.delta;
            c.P0 = Si' * sol.Pz0 * Si;
            c.Pk = cellfun(@(X) Si' * X * Si, sol.Pzk, 'UniformOutput', false);
            c.delta = sol.delta / max(diag(S))^2;
            evs = [];
            for vc = 1:size(crn, 1)
                evs = [evs; eig(sym2(cert_storage(c, crn(vc, :))))]; %#ok<AGROW>
            end
            c.epsLow = min(evs);
            c.lamUp  = max(evs);
            [c.worstCheck, c.strictCheck, c.deltaEff] = cert_check(c, Ju);
            c.verified = sol.info.ok && c.worstCheck <= cfg.check.tolSolve && c.epsLow > 0;
            c.verifiedBy = 'margin';
            if ~c.verified && sol.info.ok && c.epsLow > 0 && c.strictCheck < -cfg.check.tolSolve
                c.verified = true;          % strict form holds, smaller margin (review S16)
                c.verifiedBy = 'strict';
                c.deltaImposed = c.deltaZ;  % the margin actually proven is the smaller one
                c.deltaZ = c.deltaEff;
                c.delta = c.deltaEff / max(diag(S))^2;
            end
        else
            [c.Pz0, c.P0] = deal(zeros(n));
            [c.Pzk, c.Pk] = deal(repmat({zeros(n)}, 1, nInv));
            [c.deltaZ, c.delta, c.epsLow, c.lamUp, c.worstCheck, c.strictCheck, c.deltaEff] = deal(NaN);
            c.verified = false;
            c.verifiedBy = 'none';
        end
    end

    function [ok, sol] = solve_at(tt, boundP, deltaFixed)
        % boundP: also impose P(J) <= condMax*I at the corners.
        % deltaFixed empty: maximise delta if boundP, else feasibility with
        % delta >= deltaMin; a number: feasibility with delta = deltaFixed.
        yalmip('clear');
        P0 = sdpvar(n);
        [Pk, Qk, Fq] = storage_terms(cfg, net, n, nInv);
        if isempty(deltaFixed)
            dl = sdpvar(1);
            F = [Fq, dl >= cfg.lmi.deltaMin];
        else
            dl = deltaFixed;
            F = Fq;
        end
        if lightCorners
            Plo = P0;
            Phi = P0;
            for ii = 1:nInv
                F = [F, Eblk{ii} * Pk{ii} * Eblk{ii}' >= 0]; %#ok<AGROW>
                Plo = Plo + Jb(ii, 1) * Pk{ii};
                Phi = Phi + Jb(ii, 2) * Pk{ii};
            end
            F = [F, Plo >= eye(n)]; %#ok<AGROW>
            if boundP
                F = [F, Phi <= cfg.central.condMax * eye(n)]; %#ok<AGROW>
            end
        else
        for vv = 1:size(crn, 1)
            Pv = P0;
            for ii = 1:nInv
                Pv = Pv + crn(vv, ii) * Pk{ii};
            end
            F = [F, Pv >= eye(n)]; %#ok<AGROW>
            if boundP
                F = [F, Pv <= cfg.central.condMax * eye(n)]; %#ok<AGROW>
            end
        end
        end
        for g = 1:size(pts, 1)
            PJ = P0;
            for ii = 1:nInv
                PJ = PJ + pts(g, ii) * Pk{ii};
            end
            if ds.use
                A = A0;
                for ii = 1:nInv
                    A = A + ds.AqC{ii} / pts(g, ii);
                end
                base = PJ * A + A' * PJ + dl * eye(n);
                if ~isempty(Qk)
                    Ld = 0;
                    for ii = 1:nInv
                        Ld = Ld + tt * w(ii) * Qk{ii};
                    end
                    F = [F, sproc_lmi(base + Ld, PJ, pts(g, :), ds)]; %#ok<AGROW>
                else
                    for vv = 1:size(sg, 1)
                        Ld = 0;
                        for ii = 1:nInv
                            Ld = Ld + sg(vv, ii) * tt * w(ii) * Pk{ii};
                        end
                        F = [F, sproc_lmi(base + Ld, PJ, pts(g, :), ds)]; %#ok<AGROW>
                    end
                end
                continue
            end
            for dv = 1:numel(AqV)
                A = A0;
                for ii = 1:nInv
                    A = A + AqV{dv}{ii} / pts(g, ii);
                end
                base = PJ * A + A' * PJ + dl * eye(n);
                if ~isempty(Qk)              % slack bound of the rate term: one LMI
                    Ld = 0;
                    for ii = 1:nInv
                        Ld = Ld + tt * w(ii) * Qk{ii};
                    end
                    F = [F, -(base + Ld) >= 0]; %#ok<AGROW>
                    continue
                end
                for vv = 1:size(sg, 1)
                    Ld = 0;
                    for ii = 1:nInv
                        Ld = Ld + sg(vv, ii) * tt * w(ii) * Pk{ii};
                    end
                    F = [F, -(base + Ld) >= 0]; %#ok<AGROW>
                end
            end
        end
        if boundP && isempty(deltaFixed)
            obj = -dl;
        else
            obj = [];
        end
        tic;
        dg = optimize(F, obj, ops);
        tSolve(end + 1) = toc;
        info = check_solve(dg, F, cfg.check.tolSolve);
        ok = info.ok;
        hist(end + 1, :) = [tt, ok];
        sol.info = info;
        if ok
            sol.Pz0 = value(P0);
            sol.Pzk = cellfun(@value, Pk, 'UniformOutput', false);
            if isnumeric(dl)
                sol.delta = dl;
            else
                sol.delta = value(dl);
            end
            if ~boundP
                feas{end + 1} = struct('t', tt, 'sol', sol);
            end
        end
    end
end

function X = sym2(X)
X = (X + X') / 2;
end
