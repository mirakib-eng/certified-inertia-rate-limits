function validate_params(cfg, P)
%VALIDATE_PARAMS  Basic checks of the case data before anything runs.
%
%   validate_params(cfg, P)
%
%   Stops with an error in a real run; only warns in a dry run.

problems = {};
if ~P.complete
    problems{end+1} = 'P.complete is false (data not filled in yet)';
end
if P.nInv ~= numel(P.inv)
    problems{end+1} = 'P.nInv does not match numel(P.inv)';
end
if numel(P.gammaReq) ~= P.nInv
    problems{end+1} = 'P.gammaReq needs one value per inverter';
end

for i = 1:numel(P.inv)
    q = P.inv(i);
    if ~(numel(q.Jbox) == 2 && q.Jbox(1) > 0 && q.Jbox(1) < q.Jbox(2))
        problems{end+1} = sprintf('inverter %d: Jbox must be [Jmin Jmax] with 0 < Jmin < Jmax', i); %#ok<AGROW>
    elseif q.J0 < q.Jbox(1) || q.J0 > q.Jbox(2)
        problems{end+1} = sprintf('inverter %d: J0 is outside Jbox', i); %#ok<AGROW>
    end
    if isfield(q, 'Dbox') && ~(numel(q.Dbox) == 2 && q.Dbox(1) > 0 && q.Dbox(1) <= q.D && q.D <= q.Dbox(2))
        problems{end+1} = sprintf('inverter %d: Dbox must be [Dmin Dmax] with 0 < Dmin <= D <= Dmax', i); %#ok<AGROW>
    end
    if cfg.attack.tamperD && ~isfield(q, 'Dbox')
        problems{end+1} = sprintf('inverter %d: cfg.attack.tamperD needs P.inv(i).Dbox', i); %#ok<AGROW>
    end
    positive = [q.D q.K q.ww q.Lf q.Cf q.kpv q.kiv q.kpc q.kic q.fsw q.Imax q.Td];
    if any(~isfinite(positive) | positive <= 0) || q.Rf < 0
        problems{end+1} = sprintf('inverter %d: D, K, ww, filter, PI, fsw, Imax, Td must be positive', i); %#ok<AGROW>
    end
end

for l = 1:numel(P.lines)
    L = P.lines(l);
    buses = [L.from L.to];
    if any(buses < 1 | buses > P.net.nBus) || L.R < 0 || L.L <= 0
        problems{end+1} = sprintf('line %d: bad bus numbers or R/L values', l); %#ok<AGROW>
    end
end

g = P.gridCode;
if any([g.dfMax g.rocofMax g.Tw g.dPmax g.minUsefulDP] <= 0)
    problems{end+1} = 'grid-code limits must be positive';
end

if isempty(problems)
    log_msg(cfg, 'Parameters of case %s: OK', P.name);
    return
end
txt = sprintf('Parameters of case %s: %s', P.name, strjoin(problems, '; '));
if cfg.dryRun
    log_msg(cfg, 'WARNING: %s (ignored in a dry run)', txt);
else
    error('GFM:params', '%s', txt);
end
end
