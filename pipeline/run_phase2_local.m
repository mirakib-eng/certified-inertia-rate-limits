function out = run_phase2_local(cfg, P, R)
%RUN_PHASE2_LOCAL  Phase 2 - rate-dependent J-certificate (O2; Section 8.5,
%   Theorem 1) in its CENTRALISED form, plus the decentralisation test.
%   Checked by Gate G2.
%
%   out = run_phase2_local(cfg, P, R)
%
%   Design "centralised, enforced locally": one network storage
%   P(J) = P0 + sum_i J_i P_i certifies the closed network for all J in
%   the box and all rates |dJ_i/dt| <= gamma_i; each inverter then only
%   needs its own (Jbox_i, gamma_i) in its screening module (Phase 5).
%   The name of this file is kept for compatibility with saved results.
%
%   SAVES
%     out.kasis      sanity check: the rate LMI reproduces Mdot < 2*rho of
%                    [16] on the swing model                    (Fig. R6)
%     out.decentral  negative result: no block-diagonal (per-subsystem)
%                    certificate exists, with a dual proof     (RQ3, Table 16)
%     out.cert       centralised certificate at the largest t (gamma_i = t gammaReq_i)
%     out.gammaCert  1 x nInv certified rates [s/s]                 (Table R6)
%     out.certDeploy certificate at the DEPLOYED budgets gamma_i = tDep gammaReq_i,
%                    storage designed for the Theorem 3 bound (perf_storage);
%                    tDep = the largest of 1, 2, 4, ... (<= backoff*t*) whose
%                    certified load step reaches P.gridCode.minUsefulDP and
%                    whose update bound (7) admits cfg.screen.Tc; the storage
%                    has a guaranteed decay rate alpha.
%                    Used by the region Omega, Theorem 3, the allocation and eq. (7)
%     out.tradeoff   [t, gamma, dPmax_cert, dtMax, alpha, ok] for every budget tried (Fig. R14)

out.kasis = kasis_check(cfg, P);
if ~cfg.dryRun && ~out.kasis.pass
    warning('GFM:kasis', ['The rate LMI does not reproduce the rule of [16] on the ' ...
            'swing model. Fix this before trusting the certificates.']);
end

Jb = R.phase1.box.Jbox;
out.decentral = decentral_test(cfg, P, R.phase0, Jb);
out.cert      = central_rate_cert(cfg, P, R.phase0, Jb, 'max_t');
out.gammaCert = out.cert.gamma;

tStar = out.cert.t;
out.tradeoff = zeros(0, 6);   % [t, gamma_1, dPmax_cert, dtMax, alpha, ok]
alphaRef = -max(R.phase1.scan.maxRealEig);   % slowest frozen decay in the box [1/s]
if out.cert.verified && tStar > 0
    % Budget trade-off: larger budgets need faster updates (bound (7))
    % and leave less room for the grid-code bound. Budgets are tried from
    % the legitimate need (t = 1) upwards (x2 each step, up to backoff*t*);
    % the largest budget whose Theorem 3 bound reaches
    % P.gridCode.minUsefulDP AND whose bound (7) admits cfg.screen.Tc is
    % deployed. At t = 1 the RoCoF weight of the storage objective is
    % tuned (cfg.perf.rocofWeights); larger budgets reuse the best weight.
    tTop  = cfg.alloc.backoff * tStar;
    tList = 1;
    while tList(end) * 2 <= tTop
        tList(end + 1) = tList(end) * 2; %#ok<AGROW>
    end
    best = [];
    bestDP = -Inf;
    anyGood = false;
    wBest = 1;
    for t = tList
        if t == tList(1)
            wList = cfg.perf.rocofWeights;
        else
            wList = wBest;
        end
        c = [];
        dPm = -Inf;
        pf = [];
        for ws = wList
            cw = perf_storage(cfg, P, R.phase0, Jb, t * P.gammaReq(:)', alphaRef, ws);
            if ~cw.verified
                continue
            end
            pw = perf_cert(cfg, P, R.phase0, struct('certDeploy', cw));
            log_msg(cfg, '   RoCoF weight x%.2g: certified dPmax %.3g pu', ws, pw.dPmaxCert);
            if pw.feasible && pw.verified && pw.dPmaxCert > dPm
                c = cw;
                dPm = pw.dPmaxCert;
                pf = pw;
                wBest = ws;
            end
        end
        if isempty(c)
            % fallback: the margin-maximising certificate (no decay rate)
            log_msg(cfg, '   perf_storage failed at %.3g s/s; using the margin-maximising storage', ...
                    t * P.gammaReq(1));
            c = central_rate_cert(cfg, P, R.phase0, Jb, 'fixed', t * P.gammaReq(:)');
            c.alpha = 0;
            c.nu = [NaN NaN];
            c.inflate = 1;
            dPm = NaN;
            if c.verified
                pf  = perf_cert(cfg, P, R.phase0, struct('certDeploy', c));
                dPm = pf.dPmaxCert;
            end
        end
        c.t = t;
        c.rocofWeight = wBest;
        dtM = NaN;
        ok  = false;
        if c.verified && ~isempty(pf)
            lim = struct('cert', c, 'gamma', c.gamma, 'Jbox', Jb, 'delta', c.delta, 'lamUp', c.lamUp);
            dtb = dt_max_bound(cfg, P, R.phase0, lim);
            dtM = dtb.dtMax;
            ok  = pf.feasible && pf.verified;
        end
        out.tradeoff(end + 1, :) = [t, t * P.gammaReq(1), dPm, dtM, c.alpha, ok];
        good = ok && dPm >= P.gridCode.minUsefulDP && dtM >= cfg.screen.Tc;
        log_msg(cfg, '   trade-off: budget %.3g s/s -> certified dPmax %.3g pu, dtMax %.3g s -> %s', ...
                t * P.gammaReq(1), dPm, dtM, tf_text(good, 'accepted', 'not enough'));
        score = min(dPm / P.gridCode.minUsefulDP, dtM / cfg.screen.Tc);
        if good
            best = c;
            anyGood = true;
        elseif ok && ~anyGood && score > bestDP
            best = c;
            bestDP = score;
        end
        if ~good && ~cfg.alloc.fullTradeoff
            break                 % larger budgets only get worse
        end
    end
    if isempty(best)
        best = c;
    end
    out.certDeploy = best;
else
    out.certDeploy = out.cert;
end
end
