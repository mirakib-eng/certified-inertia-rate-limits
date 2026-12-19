% REV_ABLATION  Review (Dec 2026): ablation damping vs inertia
%   (supervisor comment 7; second review, Problem 4).
%
%   Question: is the inertia-rate limit needed by itself, or would keeping
%   (restoring) the damping at its nominal value already stop the attacks?
%
%   For every system and every damping level D = Dmin + f (Dnom - Dmin),
%   f = 0, 0.25, 0.5, 0.75, 1 (f = 0: attacker lowered D to the bottom of
%   its range, f = 1: nominal D, i.e. "damping restored"):
%     A  no defence: optimised J attacks (square wave / piecewise SQP /
%        piecewise CMA-ES; each inverter alone and all together; white box)
%        -> worst Floquet multiplier rho and growth rate sigma
%     B  J-rate limiter at the deployed gamma:
%        - worst triangle attack at gamma (the worst rate-limited family)
%        - the best attack of A passed through a slew limiter at gamma
%        -> worst rho
%     C  critical rate gamma_crit (triangle, all inverters) and its ratio
%        to the deployed gamma
%   Defences read off the table:
%     none = A at f = 0;  damping restored only = A at f = 1;
%     limiter only = B at f = 0;  both = B at f = 1.
%
%   RUN ON YOUR PC from the GFM_RateCert folder:   rev_ablation
%   ONE MATLAB SESSION. Linear Floquet analysis only (no MOSEK). Each system
%   is saved when done; run again after a stop and it continues.
%   OUTPUT results/<case>/rev_ablation.mat, log results/rev_ablation_log_<case>.txt

function rev_ablation()
cases  = {'2inv', 'cigreLV', 'cigreLV4', 'cigreLV6'};
Dfrac  = [0 0.25 0.5 0.75 1];
nSeeds = 5;                  % seeds per (target, family); the paper search used 20
root = pwd;
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
usePar = ~isempty(ver('parallel'));
if usePar
    pool = gcp('nocreate');
    if isempty(pool)
        try
            parpool('local', min(4, feature('numcores')));
        catch
            usePar = false;
        end
    end
end

summ = {};
for k = 1:numel(cases)
    cn = cases{k};
    co  = struct('caseName', cn, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
                 'continueAfterFail', false, 'useSimulink', false);
    cfg = default_settings(co, root);
    cfg.quiet = true;
    outFile = fullfile(cfg.resultsDir, 'rev_ablation.mat');
    if exist(outFile, 'file')
        t = load(outFile);
        fprintf('%s: already done (delete %s to redo)\n', cn, outFile);
        summ{end + 1} = t.AB; %#ok<SAGROW>
        continue
    end
    diary(fullfile(root, 'results', ['rev_ablation_log_' cn '.txt']));
    fprintf('\n===== ABLATION %s  %s =====\n', cn, datestr(now));
    try
        tic0 = tic;
        P   = feval(['params_' cn]);
        M   = load_phase(cfg, 0);
        S5  = load_phase(cfg, 5);
        net = M.net;
        nInv = P.nInv;
        Jb  = S5.limits.Jbox;
        gam = S5.limits.gamma(:)';
        J0  = [P.inv.J0];
        Dmin = arrayfun(@(q) q.Dbox(1), P.inv);
        Dnom = [P.inv.D];
        fprintf('states %d, J box [%g %g] s, deployed gamma %s s/s\n', size(net.Anet0, 1), ...
                Jb(1, 1), Jb(1, 2), mat2str(gam, 3));
        fprintf('D range: Dmin %s, Dnom %s\n', mat2str(Dmin, 3), mat2str(Dnom, 3));

        targets = num2cell(1:nInv);
        if nInv > 1
            targets{end + 1} = 1:nInv;
        end
        fams = {'periodic', 'piecewise', 'optimised'};
        seeds = cfg.attack.seeds(1:min(nSeeds, numel(cfg.attack.seeds)));
        jobs = struct('target', {}, 'family', {}, 'seed', {});
        for t = 1:numel(targets)
            for f = 1:numel(fams)
                for s = seeds
                    jobs(end + 1) = struct('target', targets{t}, 'family', fams{f}, 'seed', s); %#ok<AGROW>
                end
            end
        end

        AB = struct('caseName', cn, 'Dfrac', Dfrac, 'Dmin', Dmin, 'Dnom', Dnom, 'gamma', gam, ...
                    'Jbox', Jb, 'nJobs', numel(jobs), 'nSeeds', numel(seeds));
        for d = 1:numel(Dfrac)
            Dv  = Dmin + Dfrac(d) * (Dnom - Dmin);
            Mdl = struct('A0', net.Anet0, 'Aq', {net_Aq(net, Dv)});
            % frozen stability over the J box corners at this D
            fr = frozen_max_re(Mdl, Jb, J0);
            % A: undefended optimised attacks
            ta = tic;
            res = cell(1, numel(jobs));
            if usePar
                parfor j = 1:numel(jobs)
                    res{j} = run_job(jobs(j), Mdl, Jb, J0, cfg);
                end
            else
                for j = 1:numel(jobs)
                    res{j} = run_job(jobs(j), Mdl, Jb, J0, cfg);
                end
            end
            sig = cellfun(@(r) r.sigma, res);
            rho = cellfun(@(r) r.rho, res);
            [~, ib] = max(sig);
            best = res{ib};
            best.target = jobs(ib).target;
            best.family = jobs(ib).family;
            % B: J-rate limiter at the deployed gamma
            fgrid = logspace(log10(0.2), log10(30), cfg.attack.nFreqCrit);
            rhoTri = max_rho_triangle(Mdl, Jb, J0, 1:nInv, gam, fgrid, cfg.attack.nSub);
            for i = 1:nInv
                rhoTri = max(rhoTri, max_rho_triangle(Mdl, Jb, J0, i, gam, fgrid, cfg.attack.nSub));
            end
            rhoSlew = slew_replay(Mdl, best, J0, gam);
            [~, o] = sort(sig, 'descend');      % the 3 worst attacks of A, limited
            for j = 2:min(3, numel(o))
                rhoSlew = max(rhoSlew, slew_replay(Mdl, res{o(j)}, J0, gam));
            end
            % C: critical rate (all inverters together, triangle)
            gc = gamma_crit(Mdl, Jb, J0, 1:nInv, cfg);

            R = struct('Dfrac', Dfrac(d), 'D', Dv, 'frozenMaxRe', fr, ...
                       'rhoMaxUndef', max(rho), 'sigmaMaxUndef', max(sig), ...
                       'nDestab', sum(sig > 0), 'best', best, ...
                       'rhoLimTriangle', rhoTri, 'rhoLimReplay', rhoSlew, ...
                       'gammaCritCoord', gc, 'time_s', toc(ta));
            AB.level(d) = R;
            fprintf(['D = Dmin + %.2f (Dnom - Dmin): frozen max Re %.3f | NO DEFENCE: worst rho %.4f ', ...
                     '(sigma %+.3f 1/s, %d/%d attacks destabilise; best %s on %s, Tp %.3g s) | ', ...
                     'LIMITER gamma: triangle rho %.4f, replay rho %.4f | gamma_crit %.3g s/s (%.1fx deployed) | %.0f s\n'], ...
                    Dfrac(d), fr, max(rho), max(sig), sum(sig > 0), numel(jobs), best.family, ...
                    mat2str(best.target), best.Tp, rhoTri, rhoSlew, gc, gc / max(gam), toc(ta));
        end
        L = AB.level;
        fprintf('\n--- defences (worst multiplier; > 1 = destabilised) ---\n');
        fprintf('   none (D lowered, J free)            %.4f  %s\n', L(1).rhoMaxUndef, verdict(L(1).rhoMaxUndef));
        fprintf('   damping restored only (Dnom, J free) %.4f  %s\n', L(end).rhoMaxUndef, verdict(L(end).rhoMaxUndef));
        fprintf('   J-rate limiter only (D lowered)      %.4f  %s\n', max(L(1).rhoLimTriangle, L(1).rhoLimReplay), ...
                verdict(max(L(1).rhoLimTriangle, L(1).rhoLimReplay)));
        fprintf('   both (Dnom + limiter)                %.4f  %s\n', max(L(end).rhoLimTriangle, L(end).rhoLimReplay), ...
                verdict(max(L(end).rhoLimTriangle, L(end).rhoLimReplay)));
        dcrit = Dfrac(find([L.rhoMaxUndef] > 1, 1, 'last'));
        if isempty(dcrit)
            fprintf('   J-only attacks destabilise at none of the D levels tested\n');
        else
            fprintf('   J-only attacks destabilise up to D = Dmin + %.2f (Dnom - Dmin)\n', dcrit);
        end
        AB.time_s = toc(tic0);
        save(outFile, 'AB');
        summ{end + 1} = AB; %#ok<SAGROW>
        fprintf('%s done in %.1f min\n', cn, AB.time_s / 60);
    catch err
        fprintf(2, '%s FAILED: %s\n', cn, getReport(err));
    end
    diary('off');
end

fprintf('\n===== ABLATION SUMMARY (worst Floquet multiplier) =====\n');
fprintf('%-9s %10s %10s %10s %10s %12s\n', 'case', 'none', 'D only', 'limiter', 'both', 'gcrit/gam@Dnom');
for k = 1:numel(summ)
    L = summ{k}.level;
    fprintf('%-9s %10.4f %10.4f %10.4f %10.4f %12.1f\n', summ{k}.caseName, L(1).rhoMaxUndef, ...
            L(end).rhoMaxUndef, max(L(1).rhoLimTriangle, L(1).rhoLimReplay), ...
            max(L(end).rhoLimTriangle, L(end).rhoLimReplay), L(end).gammaCritCoord / max(summ{k}.gamma));
end
fprintf('*** REV_ABLATION FINISHED %s: send results/rev_ablation_log_*.txt ***\n', datestr(now));
end

% =========================================================================
function s = verdict(rho)
if rho > 1
    s = 'DESTABILISED';
else
    s = 'stable';
end
end

function fr = frozen_max_re(Mdl, Jb, J0)
n = numel(J0);
fr = -Inf;
for c = 0:2^n - 1
    b = bitget(c, 1:n);
    J = Jb(:, 1)' .* (1 - b) + Jb(:, 2)' .* b;
    fr = max(fr, max(real(eig(Amat(Mdl, J)))));
end
fr = max(fr, max(real(eig(Amat(Mdl, J0)))));
end

function A = Amat(Mdl, J)
A = Mdl.A0;
for i = 1:numel(Mdl.Aq)
    A = A + Mdl.Aq{i} / J(i);
end
end

function r = run_job(job, Mdl, Jb, J0, cfg)
rs = RandStream('mt19937ar', 'Seed', job.seed);
tg = job.target;
Ns = cfg.attack.nSegments;
switch job.family
    case 'periodic'
        nth = 2 + numel(tg) - 1;
        th0 = [log(0.5 + 15 * rand(rs)); 2 * rand(rs) - 1; 2 * pi * rand(rs, numel(tg) - 1, 1)];
        obj = @(th) -sigma_of(Mdl, pattern_periodic(th, tg, Jb, J0, cfg));
        opt = optimset('Display', 'off', 'MaxIter', cfg.attack.maxIter, ...
                       'MaxFunEvals', 4 * cfg.attack.maxIter, 'TolFun', cfg.attack.relTol);
        th  = fminsearch(obj, th0(1:nth), opt);
        pat = pattern_periodic(th, tg, Jb, J0, cfg);
    otherwise
        nth = Ns * numel(tg) + 1;
        lb  = [zeros(nth - 1, 1); log(0.02)];
        ub  = [ones(nth - 1, 1);  log(2)];
        th0 = [rand(rs, nth - 1, 1); log(0.02) + rand(rs) * (log(2) - log(0.02))];
        obj = @(th) -sigma_of(Mdl, pattern_piecewise(th, tg, Jb, J0, Ns));
        if strcmp(job.family, 'piecewise')
            opt = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', ...
                    'MaxIterations', cfg.attack.maxIter, 'OptimalityTolerance', cfg.attack.relTol);
            th  = fmincon(obj, th0, [], [], [], [], lb, ub, [], opt);
        else
            th  = cmaes_min(obj, th0, 0.3, lb, ub, cfg.attack.cmaesEvals, rs);
        end
        pat = pattern_piecewise(th, tg, Jb, J0, Ns);
end
rho = monodromy(Mdl.A0, Mdl.Aq, pat.Jseq, pat.dt);
r = struct('rho', rho, 'sigma', log(rho) / pat.Tp, 'Tp', pat.Tp, 'Jseq', pat.Jseq, 'dt', pat.dt);
end

function s = sigma_of(Mdl, pat)
rho = monodromy(Mdl.A0, Mdl.Aq, pat.Jseq, pat.dt);
s = log(max(rho, realmin)) / pat.Tp;
end

function pat = pattern_periodic(th, tg, Jb, J0, cfg)
f   = min(max(exp(th(1)), 0.1), 30);
a   = 1 / (1 + exp(-4 * th(2)));
ph  = [0; th(3:end)];
ns  = cfg.attack.nSub;
tk  = ((1:ns)' - 0.5) / ns;
Jseq = repmat(J0, ns, 1);
for k = 1:numel(tg)
    i = tg(k);
    mid = mean(Jb(i, :));
    hal = (Jb(i, 2) - Jb(i, 1)) / 2;
    Jseq(:, i) = mid + a * hal * sign(sin(2 * pi * tk + ph(k)) + eps);
end
pat.Jseq = Jseq;
pat.Tp   = 1 / f;
pat.dt   = pat.Tp / ns;
end

function pat = pattern_piecewise(th, tg, Jb, J0, Ns)
th = th(:);
Tp = exp(th(end));
U  = reshape(min(max(th(1:end-1), 0), 1), Ns, numel(tg));
Jseq = repmat(J0, Ns, 1);
for k = 1:numel(tg)
    i = tg(k);
    Jseq(:, i) = Jb(i, 1) + U(:, k) * (Jb(i, 2) - Jb(i, 1));
end
pat.Jseq = Jseq;
pat.Tp   = Tp;
pat.dt   = Tp / Ns;
end

function rho = slew_replay(Mdl, r, J0, gam)
% The attack pattern r (piecewise constant, periodic) passed through a
% slew limiter |dJ_i/dt| <= gam_i; periodic steady state, then Floquet.
m   = 32;                                     % substeps per segment
ns  = size(r.Jseq, 1);
dt  = r.dt / m;
U   = kron(r.Jseq, ones(m, 1));               % commanded J on the fine grid
y   = J0;
for p = 1:20                                  % settle to the periodic limiter output
    Y = zeros(size(U));
    for k = 1:ns * m
        y = y + max(min(U(k, :) - y, gam * dt), -gam * dt);
        Y(k, :) = y;
    end
    if p > 1 && max(abs(Y(end, :) - Yend)) < 1e-9
        break
    end
    Yend = Y(end, :);
end
rho = monodromy(Mdl.A0, Mdl.Aq, Y, dt);
end

function g = gamma_crit(Mdl, Jb, J0, tg, cfg)
fgrid = logspace(log10(0.2), log10(30), cfg.attack.nFreqCrit);
rng_  = max(Jb(tg, 2) - Jb(tg, 1));
gHi   = 2 * rng_ * fgrid(end);
if max_rho_triangle(Mdl, Jb, J0, tg, gHi, fgrid, cfg.attack.nSub) <= 1
    g = Inf;
    return
end
lo = 0;
hi = gHi;
while (hi - lo) > 0.02 * hi
    mid = (lo + hi) / 2;
    if max_rho_triangle(Mdl, Jb, J0, tg, mid, fgrid, cfg.attack.nSub) > 1
        hi = mid;
    else
        lo = mid;
    end
end
g = hi;
end

function r = max_rho_triangle(Mdl, Jb, J0, tg, gam, fgrid, ns)
if isscalar(gam)
    gam = gam * ones(1, numel(J0));
end
r  = 0;
tk = ((1:ns)' - 0.5) / ns;
tri = 1 - 4 * abs(tk - 0.5);
for f = fgrid
    Jseq = repmat(J0, ns, 1);
    for i = tg
        mid = mean(Jb(i, :));
        A   = min(gam(i) / (4 * f), (Jb(i, 2) - Jb(i, 1)) / 2);
        Jseq(:, i) = mid + A * tri;
    end
    r = max(r, monodromy(Mdl.A0, Mdl.Aq, Jseq, 1 / (f * ns)));
end
end
