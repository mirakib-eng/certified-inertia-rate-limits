function attack = attack_search(cfg, P, M, box)
%ATTACK_SEARCH  Seeded attack search and critical rates (Sec. 8.4, Table 5).
%
%   attack = attack_search(cfg, P, M, box)
%
%   Every attack is a periodic J pattern inside the certified box, so its
%   effect is measured exactly by Floquet theory: sigma = log(rho)/Tp
%   [1/s] with rho the multiplier of one period Tp. sigma > 0 means
%   repeating the pattern destabilises the system; the energy growth over
%   a horizon Ta is exp(2*sigma*Ta) (Table 5 objective).
%
%   Table 5 record for every run:
%     knowledge   'white' (true model) or 'grey' (line R, L off by up to
%                 +-30 %; the attacker optimises on the wrong model, the
%                 result is evaluated on the true one)
%     targets     each inverter alone, and all inverters together
%     families    'periodic'  square wave: frequency, amplitude, phases
%                             (fminsearch)
%                 'piecewise' Ns constant segments + period (fmincon, SQP)
%                 'optimised' same parameters, CMA-ES
%     seeds       cfg.attack.seeds, RandStream per run (reproducible)
%     horizons    cfg.attack.horizons (growth reported for each)
%   Rate-limited attacks (triangle waves at a given |dJ/dt|) give the
%   critical rates gamma_crit by bisection: the smallest rate for which a
%   destabilising attack is found (an upper estimate of the true value).
%
%   NOTE  Section 8.12 says this runs in Python/CasADi; this MATLAB version
%   is equivalent for the linear model. Keep Section 8.12 consistent.
%
%   OUTPUT
%     attack.records         struct array, one row per run and horizon (Table R4)
%     attack.destabFound     1 x nInv, a destabilising attack involves inverter i
%     attack.gammaCrit       1 x nInv critical |dJ/dt| attacking inverter i alone
%     attack.gammaCritCoord  critical rate when all inverters are attacked
%     attack.best            best attack per target set (for replay, Fig. R5)
%     attack.Dattack         damping written by the attacker (1 x nInv)

net  = M.net;
nInv = P.nInv;
Jb   = box.Jbox;
J0   = [P.inv.J0];
% Damping: with cfg.attack.tamperD the attacker first lowers D to the
% bottom of P.inv(i).Dbox (as in [14]), then shapes the J trajectory.
if cfg.attack.tamperD
    Datk = arrayfun(@(q) q.Dbox(1), P.inv);
else
    Datk = [P.inv.D];
end
trueM = struct('A0', net.Anet0, 'Aq', {net_Aq(net, Datk)});

targets = num2cell(1:nInv);
if nInv > 1
    targets{end + 1} = 1:nInv;
end

% Grey-box models: one per seed, lines off by up to +-30 %
seeds = cfg.attack.seeds;
greyM = cell(1, numel(seeds));
if any(strcmp(cfg.attack.knowledge, 'grey'))
    cq = cfg;
    cq.quiet = true;
    for s = 1:numel(seeds)
        rs = RandStream('mt19937ar', 'Seed', 10000 + seeds(s));
        Pg = P;
        for l = 1:numel(Pg.lines)
            Pg.lines(l).R = Pg.lines(l).R * (1 + 0.3 * (2 * rand(rs) - 1));
            Pg.lines(l).L = Pg.lines(l).L * (1 + 0.3 * (2 * rand(rs) - 1));
        end
        try
            eqg = equilibrium(cq, Pg);
            ng  = build_network(cq, Pg, eqg);
            greyM{s} = struct('A0', ng.Anet0, 'Aq', {net_Aq(ng, Datk)});
        catch
            greyM{s} = [];
        end
    end
end

% Job list
jobs = struct('knowledge', {}, 'target', {}, 'family', {}, 'seed', {}, 'seedIdx', {});
for kk = 1:numel(cfg.attack.knowledge)
    for t = 1:numel(targets)
        for ff = 1:numel(cfg.attack.families)
            for s = 1:numel(seeds)
                jobs(end + 1) = struct('knowledge', cfg.attack.knowledge{kk}, 'target', targets{t}, ...
                                       'family', cfg.attack.families{ff}, 'seed', seeds(s), ...
                                       'seedIdx', s); %#ok<AGROW>
            end
        end
    end
end
log_msg(cfg, '   attack_search: %d optimisation runs ...', numel(jobs));

res = cell(1, numel(jobs));
if cfg.attack.useParallel && ~isempty(ver('parallel'))
    parfor j = 1:numel(jobs)
        res{j} = run_job(jobs(j), trueM, greyM, Jb, J0, cfg);
    end
else
    for j = 1:numel(jobs)
        res{j} = run_job(jobs(j), trueM, greyM, Jb, J0, cfg);
    end
end

% Records: one row per run and horizon
records = struct('knowledge', {}, 'targets', {}, 'family', {}, 'seed', {}, 'horizon', {}, ...
                 'rho', {}, 'sigma', {}, 'Tp', {}, 'growth', {}, 'destab', {}, 'theta', {});
for j = 1:numel(jobs)
    r = res{j};
    if isempty(r)
        continue
    end
    for Ta = cfg.attack.horizons
        records(end + 1) = struct('knowledge', jobs(j).knowledge, 'targets', jobs(j).target, ...
            'family', jobs(j).family, 'seed', jobs(j).seed, 'horizon', Ta, 'rho', r.rho, ...
            'sigma', r.sigma, 'Tp', r.Tp, 'growth', exp(2 * r.sigma * Ta), ...
            'destab', r.sigma > 0, 'theta', r.theta); %#ok<AGROW>
    end
end

destab = false(1, nInv);
best = struct('targets', {}, 'family', {}, 'sigma', {}, 'Jseq', {}, 'dt', {}, 'Tp', {});
for t = 1:numel(targets)
    sel = find(arrayfun(@(r) isequal(r.targets, targets{t}), res_struct(res, jobs)));
    if isempty(sel)
        continue
    end
    sig = cellfun(@(r) r.sigma, res(sel));
    [~, k] = max(sig);
    rb = res{sel(k)};
    best(end + 1) = struct('targets', targets{t}, 'family', jobs(sel(k)).family, ...
                           'sigma', rb.sigma, 'Jseq', rb.Jseq, 'dt', rb.dt, 'Tp', rb.Tp); %#ok<AGROW>
    if rb.sigma > 0
        destab(targets{t}) = true;
    end
end

% Critical rates with rate-limited (triangle) attacks
gc = inf(1, nInv);
for i = 1:nInv
    gc(i) = gamma_crit(trueM, Jb, J0, i, cfg);
end
gcc = Inf;
if nInv > 1
    gcc = gamma_crit(trueM, Jb, J0, 1:nInv, cfg);
end

attack.records        = records;
attack.destabFound    = destab;
attack.gammaCrit      = gc;
attack.gammaCritCoord = gcc;
attack.best           = best;
attack.Dattack        = Datk;
log_msg(cfg, '   attack_search: destabilising found %s; gamma_crit %s, coordinated %.3g', ...
        mat2str(destab), mat2str(gc, 3), gcc);
end

% =========================================================================
function r = run_job(job, trueM, greyM, Jb, J0, cfg)
% One optimisation run; returns the result evaluated on the TRUE model.
r = [];
if strcmp(job.knowledge, 'grey')
    attM = greyM{job.seedIdx};
    if isempty(attM)
        return
    end
else
    attM = trueM;
end
rs = RandStream('mt19937ar', 'Seed', job.seed);
tg = job.target;
Ns = cfg.attack.nSegments;

switch job.family
    case 'periodic'
        nth = 2 + numel(tg) - 1;
        th0 = [log(0.5 + 15 * rand(rs)); 2 * rand(rs) - 1; 2 * pi * rand(rs, numel(tg) - 1, 1)];
        obj = @(th) -sigma_of(attM, pattern_periodic(th, tg, Jb, J0, cfg));
        opt = optimset('Display', 'off', 'MaxIter', cfg.attack.maxIter, ...
                       'MaxFunEvals', 4 * cfg.attack.maxIter, 'TolFun', cfg.attack.relTol);
        th  = fminsearch(obj, th0(1:nth), opt);
        pat = pattern_periodic(th, tg, Jb, J0, cfg);
    case {'piecewise', 'optimised'}
        nth = Ns * numel(tg) + 1;
        lb  = [zeros(nth - 1, 1); log(0.02)];
        ub  = [ones(nth - 1, 1);  log(2)];
        th0 = [rand(rs, nth - 1, 1); log(0.02) + rand(rs) * (log(2) - log(0.02))];
        obj = @(th) -sigma_of(attM, pattern_piecewise(th, tg, Jb, J0, Ns));
        if strcmp(job.family, 'piecewise')
            opt = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', ...
                    'MaxIterations', cfg.attack.maxIter, 'OptimalityTolerance', cfg.attack.relTol);
            th  = fmincon(obj, th0, [], [], [], [], lb, ub, [], opt);
        else
            th  = cmaes_min(obj, th0, 0.3, lb, ub, cfg.attack.cmaesEvals, rs);
        end
        pat = pattern_piecewise(th, tg, Jb, J0, Ns);
    otherwise
        error('GFM:attack', 'Unknown attack family "%s".', job.family);
end
rho = monodromy(trueM.A0, trueM.Aq, pat.Jseq, pat.dt);
r.rho   = rho;
r.Tp    = pat.Tp;
r.sigma = log(rho) / pat.Tp;
r.theta = th;
r.Jseq  = pat.Jseq;
r.dt    = pat.dt;
end

function s = sigma_of(Mdl, pat)
rho = monodromy(Mdl.A0, Mdl.Aq, pat.Jseq, pat.dt);
s = log(max(rho, realmin)) / pat.Tp;
end

function pat = pattern_periodic(th, tg, Jb, J0, cfg)
% Square waves of frequency f = exp(th(1)) (0.1-30 Hz), amplitude
% a = sigmoid(th(2)), relative phases th(3:end).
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
% Ns constant segments per target (values in [0,1] of the box), period exp(th(end)).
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

function g = gamma_crit(Mdl, Jb, J0, tg, cfg)
% Smallest |dJ/dt| for which a triangle-wave attack destabilises the system.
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
% Largest Floquet multiplier over frequencies of triangle waves with
% |dJ/dt| <= gam (amplitude limited by the box), all targets in phase.
r  = 0;
tk = ((1:ns)' - 0.5) / ns;
tri = 1 - 4 * abs(tk - 0.5);                  % triangle in [-1, 1]
for f = fgrid
    Jseq = repmat(J0, ns, 1);
    for i = tg
        mid = mean(Jb(i, :));
        A   = min(gam / (4 * f), (Jb(i, 2) - Jb(i, 1)) / 2);
        Jseq(:, i) = mid + A * tri;
    end
    r = max(r, monodromy(Mdl.A0, Mdl.Aq, Jseq, 1 / (f * ns)));
end
end

function s = res_struct(res, jobs)
% Struct array with the target of every job that produced a result.
s = struct('targets', {});
for j = 1:numel(jobs)
    if ~isempty(res{j})
        s(end + 1).targets = jobs(j).target; %#ok<AGROW>
    else
        s(end + 1).targets = NaN; %#ok<AGROW>
    end
end
end
