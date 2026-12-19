function out = alloc_core(cfg, P, M, p2, mode, gammaFixed)
%ALLOC_CORE  Stage-2 allocation with the storages P_s frozen (Proposition 2).
%
%   out = alloc_core(cfg, P, M, p2, mode)
%   out = alloc_core(cfg, P, M, p2, 'fixed', gammaFixed)
%
%   Variables (all enter LINEARLY because every storage P_s is fixed):
%   rates gamma_i, margins delta_s and kappa_i, supply matrices Pi_s
%   (the affine family Pi_s0 + sum theta Pi_sr spanning all symmetric
%   matrices), and t.
%   Constraints:
%     every inverter:   rate_lmi_J with its frozen P_i(J) at v = +-gamma_i
%     lines and loads:  lti_lmi with their frozen P_s
%     coupling (4):     N' T' blkdiag(Pi_s) T N <= 0
%   mode 'max_t'  maximise t subject to gamma_i >= t * gammaReq_i   (problem (5))
%        'equal'  one common gamma for all inverters, maximised
%        'fixed'  gamma = gammaFixed; feasibility only
%   The phase-2 solution is feasible here, so t_alloc >= t* of phase 2.
%
%   OUTPUT  .solved .verified .t .gamma .deltaZ .kappa .Pi .solveInfo .worstCheck

net  = M.net;
nInv = P.nInv;
C    = subsystem_certs(M, p2);
req  = P.gammaReq(:)';
cap  = cfg.sos.gammaBisect(2);
ops  = lmi_options(cfg);
nS   = numel(C);

yalmip('clear');
t   = sdpvar(1);
gam = sdpvar(1, nInv);
dl  = sdpvar(1, nS);
kap = sdpvar(1, nInv);
PiV = cell(1, nS);
F = [kap >= 0, gam >= 0, gam <= cap];
for k = 1:nS
    c = C{k};
    PiV{k} = sdpvar(size(c.Pi, 1));
    if c.isInv
        i = inv_index(p2, c.name);
        F = [F, rate_lmi_J(c.sysZ, c.Jbox, c.Pz0, c.Pz1, gam(i), PiV{k}, dl(k), kap(i), c.kmask), ...
             dl(k) >= cfg.lmi.deltaMin]; %#ok<AGROW>
    elseif isempty(c.Pz)
        F = [F, lti_lmi(c.sysZ, [], PiV{k}, 0)]; %#ok<AGROW>
    else
        F = [F, lti_lmi(c.sysZ, c.Pz, PiV{k}, dl(k)), dl(k) >= cfg.lmi.deltaMin]; %#ok<AGROW>
    end
end
Qc = net.N' * net.T' * blkdiag(PiV{:}) * net.T * net.N;
F  = [F, -Qc >= 0];

switch mode
    case 'max_t'
        F = [F, gam >= t * req, t >= 0];
        obj = -t;
    case 'equal'
        F = [F, gam == gam(1) * ones(1, nInv)];
        obj = -gam(1);
    case 'fixed'
        F = [F, gam == gammaFixed(:)'];
        obj = [];
    otherwise
        error('GFM:alloc', 'Unknown mode "%s".', mode);
end
dg   = optimize(F, obj, ops);
info = check_solve(dg, F, cfg.check.tolSolve);

out.solved    = info.ok;
out.solveInfo = info;
out.gamma  = value(gam);
out.kappa  = value(kap);
out.deltaZ = value(dl);
out.Pi     = cellfun(@value, PiV, 'UniformOutput', false);
if strcmp(mode, 'max_t')
    out.t = value(t);
else
    out.t = min(out.gamma ./ req);
end
out.verified   = false;
out.worstCheck = NaN;
if ~out.solved
    return
end

% Independent check with the returned numbers
rs = RandStream('mt19937ar', 'Seed', 5);
worst = -Inf;
for k = 1:nS
    c = C{k};
    if c.isInv
        i = inv_index(p2, c.name);
        worst = max(worst, rate_lmi_check(c.sysZ, c.Jbox, c.Pz0, c.Pz1, out.gamma(i), out.Pi{k}, ...
                    out.deltaZ(k), out.kappa(i), c.kmask, cfg.sos.nUnseen, rs));
    else
        if isempty(c.Pz)
            [~, L] = lti_lmi(c.sysZ, [], out.Pi{k}, 0);
        else
            [~, L] = lti_lmi(c.sysZ, c.Pz, out.Pi{k}, out.deltaZ(k));
        end
        worst = max(worst, max(eig((L + L') / 2)) / max(1, norm(L, 'fro')));
    end
end
Q = net.N' * net.T' * blkdiag(out.Pi{:}) * net.T * net.N;
qMax = max(eig((Q + Q') / 2)) / max(1, norm(Q, 'fro'));
out.worstCheck = max(worst, qMax);
out.verified   = worst <= cfg.check.tolSolve && qMax <= cfg.check.tolLMI;
end

function i = inv_index(p2, name)
i = find(cellfun(@(x) strcmp(x.name, name), p2.local));
end
