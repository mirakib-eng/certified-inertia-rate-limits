function floq = floquet_map(cfg, P, M, box)
%FLOQUET_MAP  Floquet map of periodic J switching (Phase 1, Step 2; Sec. 8.4).
%
%   floq = floquet_map(cfg, P, M, box)
%
%   Square-wave switching of J between Jmid - a*Jhalf and Jmid + a*Jhalf
%   inside the certified box, at frequency f. One period:
%       Phi = expm(A_hi T/2) * expm(A_lo T/2),  rho = max |eig(Phi)|.
%   rho > 1: the periodic attack destabilises the system (RQ1).
%   Families: each inverter alone (others at J0), all in phase, and for
%   two inverters anti-phase.
%   Damping: with cfg.attack.tamperD the attacker also lowers D to the
%   bottom of P.inv(i).Dbox (as in [14]); the map is computed at that
%   damping, and the same map at the nominal D is kept for comparison
%   (J switching alone).
%
%   OUTPUT
%     floq.freqHz, floq.amp, floq.family    grid and family names
%     floq.maxMult{k}       nFreq x nAmp multipliers of family k  (Fig. R4)
%     floq.anyUnstable      true if any multiplier > 1
%     floq.worst            family, f, a, rho of the largest multiplier
%     floq.Dattack          damping used by the attacker (1 x nInv)
%     floq.worstNominalD    worst multiplier with D at its nominal value

net  = M.net;
nInv = P.nInv;
Jb   = box.Jbox;
J0   = [P.inv.J0];
Jmid = mean(Jb, 2)';
Jh   = (Jb(:, 2) - Jb(:, 1))' / 2;
f    = logspace(log10(cfg.floquet.freqRangeHz(1)), log10(cfg.floquet.freqRangeHz(2)), cfg.floquet.nFreq);
amp  = linspace(1 / cfg.floquet.nAmp, 1, cfg.floquet.nAmp);

fam = {};
sgn = {};
for i = 1:nInv
    fam{end+1} = sprintf('inverter %d alone', i); %#ok<AGROW>
    s = zeros(1, nInv);  s(i) = 1;
    sgn{end+1} = s; %#ok<AGROW>
end
if nInv > 1
    fam{end+1} = 'all in phase';
    sgn{end+1} = ones(1, nInv);
end
if nInv == 2
    fam{end+1} = 'anti-phase';
    sgn{end+1} = [1 -1];
end

if cfg.attack.tamperD
    Datk = arrayfun(@(q) q.Dbox(1), P.inv);
else
    Datk = [P.inv.D];
end
AqAtk = net_Aq(net, Datk);
floq.Dattack = Datk;
floq.freqHz  = f;
floq.amp     = amp;
floq.family  = fam;
floq.maxMult = cell(1, numel(fam));
worst = struct('family', '', 'f', NaN, 'a', NaN, 'rho', 0);
for k = 1:numel(fam)
    s    = sgn{k};
    base = J0;
    base(s ~= 0) = Jmid(s ~= 0);
    R = zeros(numel(f), numel(amp));
    for jf = 1:numel(f)
        T = 1 / f(jf);
        for ja = 1:numel(amp)
            Jhi = base + s .* amp(ja) .* Jh;
            Jlo = base - s .* amp(ja) .* Jh;
            R(jf, ja) = monodromy(net.Anet0, AqAtk, [Jlo; Jhi], T / 2);
            if R(jf, ja) > worst.rho
                worst = struct('family', fam{k}, 'f', f(jf), 'a', amp(ja), 'rho', R(jf, ja));
            end
        end
    end
    floq.maxMult{k} = R;
end
floq.anyUnstable = worst.rho > 1;
floq.worst = worst;

% Same families at the nominal damping (J switching alone), full amplitude
rn = 0;
for k = 1:numel(fam)
    s = sgn{k};
    base = J0;
    base(s ~= 0) = Jmid(s ~= 0);
    for jf = 1:numel(f)
        rn = max(rn, monodromy(net.Anet0, net.Anetq, [base - s .* Jh; base + s .* Jh], 1 / (2 * f(jf))));
    end
end
floq.worstNominalD = rn;
log_msg(cfg, ['   floquet_map: largest multiplier %.3f (%s, %.2f Hz, amplitude %.2f) with D = %s; ' ...
              'J switching alone at nominal D: %.3f'], worst.rho, worst.family, worst.f, worst.a, ...
        mat2str(Datk, 3), rn);
end
