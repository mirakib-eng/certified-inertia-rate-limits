function base = baselines(cfg, P, M, p2)
%BASELINES  Allocation baselines (Section 8.7; Fig. R8, Table R7).
%
%   base = baselines(cfg, P, M, p2)
%
%   equalSplit     one common budget for every inverter, the largest the
%                  network certificate allows (central_rate_cert 'equal')
%   kasisRule      the local inertia rule of [16] at each bus:
%                  gamma_i = 2 (K_i + D_i) with the lowest damping D_i the
%                  attacker can write; is it certified for the network?
%   decentralised  per-inverter certificates (Theorem 2): impossible for
%                  this model (decentral_test), so no budget at all
%   t = min_i gamma_i / gammaReq_i for each.
%
%   OUTPUT  base.<name>.gamma, .t, .certified

req = P.gammaReq(:)';
Jb  = p2.cert.Jbox;

if all(req == req(1))
    r = p2.cert;              % equal requirements: equal split = Phase-2 certificate
else
    r = central_rate_cert(cfg, P, M, Jb, 'equal');
end
base.equalSplit = struct('gamma', r.gamma, 't', min(r.gamma ./ req), 'certified', r.verified);

Dk = [P.inv.D];
if cfg.attack.tamperD
    Dk = arrayfun(@(q) q.Dbox(1), P.inv);   % the rule must hold at the lowest damping
end
gk = 2 * ([P.inv.K] + Dk);
log_msg(cfg, '   Kasis local rule [16]: is gamma = %s s/s certifiable for the network? (fixed-rate test below)', ...
        mat2str(gk, 3));
r  = central_rate_cert(cfg, P, M, Jb, 'fixed', gk);
if ~r.verified
    log_msg(cfg, ['   -> no network certificate at the Kasis rates (LMIs infeasible; "t = 0" above means ' ...
                  '"no certificate", not an error). This is NOT a proof of instability.']);
end
base.kasisRule = struct('gamma', gk, 't', min(gk ./ req), 'certified', r.verified);

d = p2.decentral;
base.decentralised = struct('gamma', NaN(1, P.nInv), 't', 0, 'certified', d.exists, ...
                            'proven', d.proven);

log_msg(cfg, ['   baselines: equal split gamma = %.3g (t = %.3g, cert %d); Kasis rule %s ' ...
              '(t = %.3g, cert %d); decentralised: certificate exists %d'], ...
        base.equalSplit.gamma(1), base.equalSplit.t, base.equalSplit.certified, mat2str(gk, 3), ...
        base.kasisRule.t, base.kasisRule.certified, d.exists);
end
