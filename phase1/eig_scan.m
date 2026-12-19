function scan = eig_scan(cfg, P, M)
%EIG_SCAN  Eigenvalue scan of the J box (Phase 1, Step 1; Sec. 8.4).
%   EXPLORATION ONLY - it suggests a box; sos_frozen_box certifies it.
%
%   scan = eig_scan(cfg, P, M)
%
%   For every grid point J in P.inv(i).Jbox, max real part of
%   eig(Anet0 + sum_i Aq{i}(D)/J_i), worst over the damping corners
%   (d_vertices) when the attacker may write D. The suggested box is the largest
%   scaled copy of the box around J0 whose grid points are all stable.
%
%   OUTPUT
%     scan.Jgrid         nPts x nInv grid points
%     scan.maxRealEig    nPts x 1 largest real part             (Fig. R3)
%     scan.modeFreqHz    electromechanical modes at J0 [Hz] and damping
%     scan.suggestedBox  nInv x 2

net  = M.net;
nInv = P.nInv;
Jb   = vertcat(P.inv.Jbox);
J0   = [P.inv.J0];
nG   = cfg.scan.nGrid;
if nInv > 2
    nG = max(3, round(cfg.scan.maxPoints^(1/nInv)));
end
grids = cell(1, nInv);
for i = 1:nInv
    grids{i} = linspace(Jb(i, 1), Jb(i, 2), nG);
end
G = cell(1, nInv);
[G{:}] = ndgrid(grids{:});
pts = zeros(numel(G{1}), nInv);
for i = 1:nInv
    pts(:, i) = G{i}(:);
end

DV  = d_vertices(cfg, P);              % damping corners (attacker may write D)
AqV = arrayfun(@(v) net_Aq(net, DV(v, :)), 1:size(DV, 1), 'UniformOutput', false);
maxRe = -Inf(size(pts, 1), 1);
for k = 1:size(pts, 1)
    for v = 1:size(DV, 1)
        maxRe(k) = max(maxRe(k), max(real(eig(net_A(net, pts(k, :), AqV{v})))));
    end
end

box = [];
for s = [1 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1]
    lo = J0' - s * (J0' - Jb(:, 1));
    hi = J0' + s * (Jb(:, 2) - J0');
    in = all(pts >= lo' - 1e-12 & pts <= hi' + 1e-12, 2);
    if all(maxRe(in) < 0)
        box = [lo, hi];
        break
    end
end
if isempty(box)
    box = [J0' J0'];
    log_msg(cfg, '   eig_scan: no stable box around J0 found on the grid.');
end

lam = eig(net_A(net, J0, net.Anetq));
sel = imag(lam) > 0 & imag(lam) < 2*pi*20;
lam = lam(sel);
zeta = -real(lam) ./ abs(lam);
[zeta, o] = sort(zeta);
lam = lam(o);

scan.Jgrid        = pts;
scan.maxRealEig   = maxRe;
scan.modeFreqHz   = imag(lam(:))' / (2*pi);
scan.modeDamping  = zeta(:)';
scan.suggestedBox = box;
log_msg(cfg, '   eig_scan: %d points, max Re = %.3f; suggested box %s', ...
        size(pts, 1), max(maxRe), mat2str(box, 3));
end

function A = net_A(net, J, Aq)
A = net.Anet0;
for i = 1:numel(Aq)
    A = A + Aq{i} / J(i);
end
end
