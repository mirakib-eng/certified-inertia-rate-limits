function cert = perf_storage(cfg, P, M, Jb, gamma, alphaRef, wScale)
%PERF_STORAGE  Deployed network certificate designed for the grid-code
%   bound of Theorem 3 (Section 8.6) at fixed rate budgets gamma.
%
%   cert = perf_storage(cfg, P, M, Jb, gamma, alphaRef)
%   cert = perf_storage(cfg, P, M, Jb, gamma, alphaRef, wScale)   RoCoF weight x wScale
%
%   Rate condition with a GUARANTEED DECAY RATE alpha (storage
%   P(J) = P0 + sum J_i P_i, on the J grid, |v_i| <= gamma_i):
%       He(P(J)A(J)) + sum v_i P_i + 2 alpha P(J) + delta I <= 0
%   so dV/dt <= -2 alpha V. alpha is the first of
%   cfg.perf.alphaFrac * alphaRef (alphaRef = slowest frozen decay in the
%   box, phase 1) for which the certificate is feasible and verified.
%   A real decay rate is what makes the region Omega and the update
%   bound (7) meaningful (both are computed in the storage metric).
%   Among storages with that alpha,
%   but the storage is chosen to make the Theorem 3 peaks small instead of
%   maximising delta (a large delta gives an ill-conditioned P and a loose
%   bound). With V(0) = dP^2 Ed' P Ed (Ed: equilibrium shift per unit step):
%       Ed' P(J) Ed <= 1                        at the box corners (ell1 <= 1)
%       [P(J) h_i'; h_i nu_f]           >= 0    at the corners  (h P^-1 h' convex in J)
%       [P(J) r_i'; r_i nu_r J_i^2]     >= 0    at the grid points (RoCoF row r_i / J_i)
%   minimise  nu_f + w nu_r,  w = (dfMax / rocofMax)^2
%   so |delta f_i - steady| <= dP sqrt(nu_f) and RoCoF_i <= dP sqrt(nu_r).
%   perf_cert then evaluates the exact bounds with the returned storage.
%
%   The LMI is imposed on the grid with the rates inflated by a factor
%   (1, 1.2, 1.5, tried in turn) until the independent unseen-point check
%   at the true rates passes; the factor used is saved.
%
%   OUTPUT  same fields as central_rate_cert, plus cert.alpha,
%           cert.nu = [nu_f nu_r], cert.inflate

net  = M.net;
nInv = P.nInv;
J0   = [P.inv.J0];
gamma = gamma(:)';

Anom = net.Anet0;
for i = 1:nInv
    Anom = Anom + net.Anetq{i} / J0(i);
end
S   = state_scaling(Anom);
Si  = diag(1 ./ diag(S));
A0  = Si * net.Anet0 * S;
Aq  = cellfun(@(X) Si * X * S, net.Anetq, 'UniformOutput', false);
n   = size(A0, 1);
DV  = d_vertices(cfg, P);
AqV = cell(1, size(DV, 1));
HrV = cell(1, size(DV, 1));        % RoCoF rows depend on D: r_i = fb * row omega_i of Aq_i(D)
iw  = net.lay.iOmega;
for v = 1:size(DV, 1)
    Aqp = net_Aq(net, DV(v, :));
    AqV{v} = cellfun(@(X) Si * X * S, Aqp, 'UniformOutput', false);
    Hv = zeros(nInv, n);
    for i = 1:nInv
        Hv(i, :) = P.base.fb * Aqp{i}(iw(i), :) * S;
    end
    HrV{v} = Hv;
end
ds = damping_sproc(cfg, P, net, S);   % 4+ inverters: one LMI for all dampings
% The RoCoF row of inverter i depends only on its own damping D_i, so the
% damping corners give just two distinct rows per inverter: impose those
% (2 nInv LMIs per grid point instead of nInv 2^nInv).
HrI = cell(1, nInv);
for i = 1:nInv
    R = cell2mat(cellfun(@(H) H(i, :), HrV(:), 'UniformOutput', false));
    [~, keep] = unique(round(R / max(1, max(abs(R(:)))) * 1e10), 'rows', 'stable');
    HrI{i} = R(keep, :);
end
ops = lmi_options(cfg);
nU = cfg.central.nUnseen;
if nInv >= 6                                   % review S16: memory and check cost
    nU = min(nU, 300);
    if strcmpi(cfg.solver.name, 'mosek')
        ops.mosek.MSK_IPAR_NUM_THREADS = 2;
    end
end
Edz = Si * M.eq.Ed(:);
Edz = Edz / norm(Edz);       % only the direction matters (V(0) scales with P)
Hf  = net.H.df * S;
% Normalise the output rows (they can be ~1e3 in scaled coordinates, which
% gives MOSEK "numerical problems"); nu is rescaled back after the solve.
sf  = max(vecnorm(Hf, 2, 2));
sr  = max(cellfun(@(H) max(vecnorm(H, 2, 2)), HrI));
Hf  = Hf / sf;
HrI = cellfun(@(H) H / sr, HrI, 'UniformOutput', false);
w   = (P.gridCode.dfMax / P.gridCode.rocofMax)^2;
if nargin >= 7 && ~isempty(wScale)
    w = w * wScale;           % shift the objective towards |delta f| (wScale < 1) or RoCoF
end

[~, pts0] = cert_grid(cfg, Jb);
sg  = 2 * (dec2bin(0:2^nInv - 1) - '0') - 1;
crn = zeros(2^nInv, nInv);
for v = 1:2^nInv
    crn(v, :) = Jb(sub2ind(size(Jb), 1:nInv, 1 + (sg(v, :) > 0)));
end
rs = RandStream('mt19937ar', 'Seed', 6);
Ju = Jb(:, 1)' + rand(rs, nU, nInv) .* (Jb(:, 2) - Jb(:, 1))';
% Independent verification set (fresh seed, never added to the grid). The
% refinement below adds violated points of Ju to the grid, so Ju alone is
% then no longer an unseen set; Jv stays unseen.
rv = RandStream('mt19937ar', 'Seed', 7);
Jv = Jb(:, 1)' + rand(rv, 2 * nU, nInv) .* (Jb(:, 2) - Jb(:, 1))';
nAdd = 8;
if isfield(cfg.perf, 'nRefineAdd')
    nAdd = cfg.perf.nRefineAdd;
end

if nargin < 6 || isempty(alphaRef)
    alphaList = 0;
else
    alphaList = [cfg.perf.alphaFrac(:)' * alphaRef, 0];
end
% Where the RoCoF LMIs are imposed. MOSEK has failed without returning a
% solution ("Unrecognized field name sol") when these LMIs were many; on such
% a solver error the next, lighter mode is used. perf_cert evaluates the
% exact RoCoF bound afterwards in every mode.
modes = {'grid', 'corners', 'none'};
mi = 1;
if strcmp(cfg.perf.rocofMode, 'auto')
    if nInv >= 4
        % 4+ inverters (71 states): 'corners' always ended in a MOSEK
        % solver error, and once (28-Nov-2026) in a hard crash inside
        % mosek64_11_2.dll that closed MATLAB. Go straight to 'none'; the
        % exact RoCoF bound is evaluated afterwards in perf_cert anyway.
        mi = 3;
    end
else
    mi = find(strcmp(modes, cfg.perf.rocofMode));
end
Jroc = [crn; mean(Jb, 2)'];          % box corners and centre ('corners' mode)

cert = [];
% Retries when a solve succeeds but the unseen-point check fails: first a
% larger LMI margin delta (absorbs the variation between grid points; the
% 71-state case missed the check by 3e-7 with delta = 1e-6), then a larger
% rate inflation.
% retry = [inflation, minimal margin, back-off]. Back-off: after the
% nu-optimal solve, solve again with nu_f (and nu_r) <= cfg.perf.backoff x
% optimum while MAXIMISING the margin delta. The nu-optimal point lies on
% the boundary of the LMIs, where a 71-state problem is only met to solver
% precision (unseen check 3e-7 > 1e-7, whatever the minimal margin); the
% backed-off point is strictly inside, at a 5 % cost in nu.
bo = 1.05;
if isfield(cfg.perf, 'backoff')
    bo = cfg.perf.backoff;
end
% Rows 3+: ADAPTIVE GRID. The 71-state case missed the check by 2-3e-7
% with any margin and with inflated rates: the storage fails BETWEEN the 3
% log-spaced grid points per J. After each failed back-off solve the nAdd
% worst violated points of Ju are added to the grid and the problem is
% solved again; the certificate is then verified on the fresh set Jv.
retry = [1 cfg.lmi.deltaMin 0; 1 cfg.lmi.deltaMin 1; 1 cfg.lmi.deltaMin 1; ...
         1 cfg.lmi.deltaMin 1; 1 cfg.lmi.deltaMin 1];
% Grid points added in an earlier call for the same model and box (other
% RoCoF weights and budgets of Phase 2) are reused: such a call starts at
% the back-off row on the refined grid. Jv is never added, so the check on
% Jv stays independent.
persistent refineCache
for al = alphaList
extra = zeros(0, nInv);
rt0 = 1;
if ~isempty(refineCache) && refineCache.n == n && isequal(refineCache.Jb, Jb) && ...
        refineCache.alpha == al && ~isempty(refineCache.extra)
    extra = refineCache.extra;
    rt0 = 2;
end
for rt = rt0:size(retry, 1)
  pts = [pts0; extra];
  infl  = retry(rt, 1);
  dlMin = retry(rt, 2);
  useBO = retry(rt, 3) > 0;
  while true
    yalmip('clear');
    P0 = sdpvar(n);
    [Pk, Qk, Fq] = storage_terms(cfg, net, n, nInv);
    dl  = sdpvar(1);
    nuf = sdpvar(1);
    nur = sdpvar(1);
    F = [Fq, dl >= dlMin];
    if nInv >= 6
        % 6+ inverters (review S16): the 2^n corner LMIs ran MOSEK out of
        % memory. With P_i >= 0 on its block, P(J) is smallest at Jmin and
        % Ed' P Ed largest at Jmax, so one LMI each is sufficient.
        Plo = P0;
        Phi = P0;
        for i = 1:nInv
            ix = net.lay.subs{i}.ix;
            Eb = zeros(numel(ix), n);
            Eb(:, ix) = eye(numel(ix));
            F = [F, Eb * Pk{i} * Eb' >= 0]; %#ok<AGROW>
            Plo = Plo + Jb(i, 1) * Pk{i};
            Phi = Phi + Jb(i, 2) * Pk{i};
        end
        F = [F, Plo >= cfg.lmi.epsP * eye(n), Edz' * Phi * Edz <= 1]; %#ok<AGROW>
        for i = 1:nInv
            F = [F, [Plo, Hf(i, :)'; Hf(i, :), nuf] >= 0]; %#ok<AGROW>
        end
    else
    for v = 1:size(crn, 1)
        Pv = P0;
        for i = 1:nInv
            Pv = Pv + crn(v, i) * Pk{i};
        end
        F = [F, Pv >= cfg.lmi.epsP * eye(n), Edz' * Pv * Edz <= 1]; %#ok<AGROW>
        for i = 1:nInv
            F = [F, [Pv, Hf(i, :)'; Hf(i, :), nuf] >= 0]; %#ok<AGROW>
        end
    end
    end
    for g = 1:size(pts, 1)
        PJ = P0;
        for i = 1:nInv
            PJ = PJ + pts(g, i) * Pk{i};
        end
        if ds.use
            A = A0;
            for i = 1:nInv
                A = A + ds.AqC{i} / pts(g, i);
            end
            base = PJ * A + A' * PJ + 2 * al * PJ + dl * eye(n);
            if ~isempty(Qk)
                Ld = 0;
                for i = 1:nInv
                    Ld = Ld + infl * gamma(i) * Qk{i};
                end
                F = [F, sproc_lmi(base + Ld, PJ, pts(g, :), ds)]; %#ok<AGROW>
            else
                for v = 1:size(sg, 1)
                    Ld = 0;
                    for i = 1:nInv
                        Ld = Ld + sg(v, i) * infl * gamma(i) * Pk{i};
                    end
                    F = [F, sproc_lmi(base + Ld, PJ, pts(g, :), ds)]; %#ok<AGROW>
                end
            end
        end
        for dv = 1:numel(AqV) * ~ds.use
            A = A0;
            for i = 1:nInv
                A = A + AqV{dv}{i} / pts(g, i);
            end
            base = PJ * A + A' * PJ + 2 * al * PJ + dl * eye(n);
            if ~isempty(Qk)                  % slack bound of the rate term: one LMI
                Ld = 0;
                for i = 1:nInv
                    Ld = Ld + infl * gamma(i) * Qk{i};
                end
                F = [F, -(base + Ld) >= 0]; %#ok<AGROW>
            else
                for v = 1:size(sg, 1)
                    Ld = 0;
                    for i = 1:nInv
                        Ld = Ld + sg(v, i) * infl * gamma(i) * Pk{i};
                    end
                    F = [F, -(base + Ld) >= 0]; %#ok<AGROW>
                end
            end
        end
        if strcmp(modes{mi}, 'grid')
            for i = 1:nInv
                for r = 1:size(HrI{i}, 1)
                    h = HrI{i}(r, :);
                    F = [F, [PJ, h'; h, nur * pts(g, i)^2] >= 0]; %#ok<AGROW>
                end
            end
        end
    end
    if strcmp(modes{mi}, 'corners')
        for g = 1:size(Jroc, 1)
            PJ = P0;
            for i = 1:nInv
                PJ = PJ + Jroc(g, i) * Pk{i};
            end
            for i = 1:nInv
                for r = 1:size(HrI{i}, 1)
                    h = HrI{i}(r, :);
                    F = [F, [PJ, h'; h, nur * Jroc(g, i)^2] >= 0]; %#ok<AGROW>
                end
            end
        end
    end
    if strcmp(modes{mi}, 'none')
        obj = nuf;
    else
        obj = nuf + w * (sr / sf)^2 * nur;
    end
    tic;
    dg = optimize(F, obj, ops);
    tS = toc;
    info = check_solve(dg, F, cfg.check.tolSolve);
    if ~info.ok && info.code == 4 && isfinite(info.minPrimalResidual) && ...
            info.minPrimalResidual >= -cfg.check.tolSolve
        % MOSEK "numerical problems" but the returned point satisfies every
        % constraint: accept it; the independent unseen-point check below
        % decides whether the certificate is verified.
        info.ok = true;
        info.text = [info.text ' (accepted: residuals OK)'];
    end
    if ~info.ok && (info.code == 9 || contains(info.text, 'Unknown problem')) && mi < numel(modes)
        log_msg(cfg, '   perf_storage: solver error with RoCoF LMIs on the %s; retrying with them on the %s.', ...
                modes{mi}, strrep(modes{mi + 1}, 'none', 'objective only (none)'));
        mi = mi + 1;
        continue
    end
    break
  end
    if useBO && info.ok
        nf0 = value(nuf);
        nr0 = value(nur);
        F2 = [F, nuf <= bo * nf0, dl <= 1e3];
        if ~strcmp(modes{mi}, 'none')
            F2 = [F2, nur <= bo * nr0];
        end
        dg = optimize(F2, -dl, ops);
        info = check_solve(dg, F2, cfg.check.tolSolve);
        if ~info.ok && info.code == 4 && isfinite(info.minPrimalResidual) && ...
                info.minPrimalResidual >= -cfg.check.tolSolve
            info.ok = true;
            info.text = [info.text ' (accepted: residuals OK)'];
        end
        info.text = [info.text sprintf(' (back-off %.2f, margin maximised)', bo)];
    end
    c.mode  = 'perf';
    c.rocofMode = modes{mi};
    c.t     = 1;
    c.gamma = gamma;
    c.Jbox  = Jb;
    c.S     = S;
    c.A0z   = A0;
    c.Aqz   = Aq;
    c.AqzV  = AqV;
    c.Dvertices = DV;
    c.history = zeros(0, 2);
    c.inflate = infl;
    c.alpha   = al;
    c.solveInfo = info;
    c.solveInfo.gridPoints = size(pts, 1);
    c.solveInfo.timePerSolve = tS;
    c.solveInfo.nStates = n;
    if ~info.ok
        log_msg(cfg, '   perf_storage: alpha %.3g, inflation %.1f not solved (%s)%s.', al, infl, info.text, ...
                mosek_msg(dg));
        cert = fail_pack(c, n, nInv);
        if useBO && rt < size(retry, 1)
            continue                % back-off solve failed: try the next row (inflated grid)
        end
        break                       % infeasible: a larger margin or inflation will not help, try a smaller alpha
    end
    c.Pz0 = value(P0);
    c.Pzk = cellfun(@value, Pk, 'UniformOutput', false);
    c.deltaZ = value(dl);
    c.P0 = Si' * c.Pz0 * Si;
    c.Pk = cellfun(@(X) Si' * X * Si, c.Pzk, 'UniformOutput', false);
    c.delta = c.deltaZ / max(diag(S))^2;
    c.nu = [value(nuf) * sf^2, value(nur) * sr^2];
    if strcmp(modes{mi}, 'none')
        c.nu(2) = NaN;
    end
    ev = [];
    for v = 1:size(crn, 1)
        Pv = cert_storage(c, crn(v, :));
        ev = [ev; eig((Pv + Pv') / 2)]; %#ok<AGROW>
    end
    c.epsLow = min(ev);
    c.lamUp  = max(ev);
    wk = zeros(size(Ju, 1), 1);
    sk = zeros(size(Ju, 1), 1);
    dk = zeros(size(Ju, 1), 1);
    for k = 1:size(Ju, 1)
        [wk(k), sk(k), dk(k)] = cert_check(c, Ju(k, :));
    end
    [wv, sv, dv_] = cert_check(c, Jv);
    c.worstCheck = max([wk; wv]);
    % Strict form (review S16): the imposed margin delta is only a cushion
    % for the points between the grid; Theorems 1-3 need the strict
    % inequality. If it holds at every unseen point with a smaller margin
    % dEff > 0, the certificate is accepted and dEff is reported.
    c.strictCheck = max([sk; sv]);
    c.deltaEff = min([dk; dv_]);
    c.verifiedBy = 'margin';
    c.solveInfo.extraGridPoints = size(extra, 1);
    c.verified = info.ok && c.worstCheck <= cfg.check.tolSolve && c.epsLow > 0;
    if ~c.verified && info.ok && c.epsLow > 0 && c.strictCheck < -cfg.check.tolSolve
        c.verified = true;
        c.verifiedBy = 'strict';
        c.deltaImposed = c.deltaZ;        % the margin actually proven is the smaller one
        c.deltaZ = c.deltaEff;
        c.delta = c.deltaEff / max(diag(S))^2;
    end
    if ~c.verified && useBO
        [ws, ord] = sort(wk, 'descend');
        bad = ord(ws > cfg.check.tolSolve);
        extra = [extra; Ju(bad(1:min(nAdd, numel(bad))), :)]; %#ok<AGROW>
    end
    cert = c;
    log_msg(cfg, ['   perf_storage (RoCoF LMIs: ' modes{mi} '): gamma %s s/s, decay alpha %.3g 1/s (grid inflation %.1f%s): ' ...
                  'grid %d (+%d adaptive) pts, sqrt(nu_f) %.3g Hz/pu, sqrt(nu_r) %.3g Hz/s/pu, margin %.2g, unseen check %.2e, strict %.2e (eff. margin %.2g), verified %d (%s)'], ...
            mat2str(gamma, 3), al, infl, yesno_bo(useBO, bo), size(pts0, 1), size(pts, 1) - size(pts0, 1), ...
            sqrt(c.nu(1)), sqrt(c.nu(2)), c.deltaZ, c.worstCheck, c.strictCheck, c.deltaEff, c.verified, c.verifiedBy);
    if c.verified
        if ~isempty(extra)
            refineCache = struct('n', n, 'Jb', Jb, 'alpha', al, 'extra', extra);
        end
        return
    end
end
end
end

function s = yesno_bo(use, bo)
if use
    s = sprintf(', back-off %.2f', bo);
else
    s = '';
end
end

function c = fail_pack(c, n, nInv)
[c.Pz0, c.P0] = deal(zeros(n));
[c.Pzk, c.Pk] = deal(repmat({zeros(n)}, 1, nInv));
[c.deltaZ, c.delta, c.epsLow, c.lamUp, c.worstCheck, c.strictCheck, c.deltaEff] = deal(NaN);
c.verifiedBy = 'none';
c.nu = [NaN NaN];
c.verified = false;
end

function t = mosek_msg(dg)
% MOSEK's own response code, if YALMIP passed it on (diagnosis only)
t = '';
try
    r = dg.solveroutput.res;
    t = sprintf(' [MOSEK: %s %s]', r.rcodestr, r.rmsg);
catch
end
end
