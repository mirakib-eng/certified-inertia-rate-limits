function dec = decentral_test(cfg, P, M, Jb)
%DECENTRAL_TEST  Does a decentralised (block-diagonal) certificate exist?
%   Negative-result test for RQ3 (risk "inverters not passive", Table 16).
%
%   dec = decentral_test(cfg, P, M, Jb)
%
%   Theorem 2 composes per-subsystem storages, i.e. it needs a network
%   storage that is BLOCK DIAGONAL in the subsystem partition. Whatever
%   supply rates are used, such a certificate implies a block-diagonal
%   Lyapunov matrix of the frozen network. So if none exists even for
%   frozen J, no decentralised rate certificate can exist.
%
%   PRIMAL  for each partition and frozen J:
%           max d  s.t.  0 <= P <= I,  P block diagonal,  He(P A(J)) + d I <= 0
%           d > tol  <=>  a block-diagonal certificate exists
%           (d = 0 is always feasible with P = 0, so "d ~ 0" means none exists)
%   DUAL    (theorem of alternatives, a PROOF of non-existence):
%           max s  s.t.  Z >= 0,  trace Z = 1,  Blk_k(A Z + Z A') >= s I  for all blocks k
%           If s >= 0, then for any block-diagonal P > 0:
%           trace(He(P A) Z) = sum_k trace(P_k Blk_k(AZ + ZA')) >= 0,
%           so He(P A) < 0 is impossible. Z is re-checked with eig only.
%
%   Partitions tested (at J0; the subsystem partition also at every box corner):
%     'subsystems'   one block per inverter, line and load (Theorem 2)
%     'inv+grid'     one block per inverter, all lines/loads in one block
%     'full'         one block (centralised; must exist)
%
%   OUTPUT
%     dec.exists          a decentralised certificate exists (subsystem partition, all J tested)
%     dec.margin          d for each partition at J0       (struct)
%     dec.cornerMargin    d of the subsystem partition at each box corner
%     dec.fullMargin      d of the full storage at J0 (> 0 expected)
%     dec.dual            .s .minEigZ .verified  (proof of non-existence at J0)
%     dec.proven          dual certificate verified with s >= -tol

net  = M.net;
lay  = net.lay;
nInv = P.nInv;
J0   = [P.inv.J0];
tol  = cfg.decentral.tol;
ops  = lmi_options(cfg);

Aof = @(J) net_A(net, J);
Anom = Aof(J0);
S  = state_scaling(Anom);       % diagonal scaling keeps every partition block diagonal
Si = diag(1 ./ diag(S));
n  = size(Anom, 1);

% ---- Partitions ----
subsBlocks = {};
gridIx = [];
invBlocks = {};
for k = 1:numel(lay.subs)
    ix = lay.subs{k}.ix;
    if isempty(ix)
        continue
    end
    subsBlocks{end + 1} = ix(:)'; %#ok<AGROW>
    if strcmp(lay.subs{k}.kind, 'inv')
        invBlocks{end + 1} = ix(:)'; %#ok<AGROW>
    else
        gridIx = [gridIx, ix(:)']; %#ok<AGROW>
    end
end
parts = struct('name', {'subsystems', 'inv+grid', 'full'}, ...
               'blocks', {subsBlocks, [invBlocks, {gridIx}], {1:n}});

% ---- Primal margins at J0 ----
Az0 = Si * Anom * S;
for p = 1:numel(parts)
    dec.margin.(strrep(parts(p).name, '+', '_')) = primal(Az0, parts(p).blocks);
end
dec.fullMargin = dec.margin.full;

% ---- Subsystem partition at the box corners ----
sg = 2 * (dec2bin(0:2^nInv - 1) - '0') - 1;
dec.corners = zeros(2^nInv, nInv);
dec.cornerMargin = zeros(1, 2^nInv);
for v = 1:2^nInv
    Jv = Jb(sub2ind(size(Jb), 1:nInv, 1 + (sg(v, :) > 0)));
    dec.corners(v, :) = Jv;
    dec.cornerMargin(v) = primal(Si * Aof(Jv) * S, subsBlocks);
end

% ---- Dual certificate at J0 (subsystem partition) ----
yalmip('clear');
Z = sdpvar(n);
s = sdpvar(1);
F = [Z >= 0, trace(Z) == 1];
W = Az0 * Z + Z * Az0';
for b = 1:numel(subsBlocks)
    ix = subsBlocks{b};
    F = [F, W(ix, ix) >= s * eye(numel(ix))]; %#ok<AGROW>
end
dg = optimize(F, -s, ops);
dec.dual.solverCode = dg.problem;
if dg.problem == 0 || dg.problem == 4
    Zv = value(Z);
    Zv = (Zv + Zv') / 2;
    Wv = Az0 * Zv + Zv * Az0';
    mb = Inf;
    for b = 1:numel(subsBlocks)
        ix = subsBlocks{b};
        mb = min(mb, min(eig((Wv(ix, ix) + Wv(ix, ix)') / 2)));
    end
    dec.dual.s       = value(s);
    dec.dual.minEigZ = min(eig(Zv));
    dec.dual.minBlockEig = mb;              % independent recomputation of s
    dec.dual.traceZ  = trace(Zv);
    dec.dual.verified = dec.dual.minEigZ >= -tol && mb >= -tol && abs(trace(Zv) - 1) < 1e-6;
else
    [dec.dual.s, dec.dual.minEigZ, dec.dual.minBlockEig, dec.dual.traceZ] = deal(NaN);
    dec.dual.verified = false;
end

dec.partitions = {parts.name};
dec.exists = dec.margin.subsystems > tol && all(dec.cornerMargin > tol);
dec.proven = ~dec.exists && dec.dual.verified;
log_msg(cfg, ['   decentral_test: margin per subsystem %.2e, inverters+grid %.2e, full %.2e; ' ...
              'corners %s -> decentralised certificate exists: %s (dual proof: s = %.2e, verified %d)'], ...
        dec.margin.subsystems, dec.margin.inv_grid, dec.margin.full, mat2str(dec.cornerMargin, 2), ...
        tf_text(dec.exists, 'yes', 'NO'), dec.dual.s, dec.dual.verified);

    % ---------------------------------------------------------------------
    function d = primal(Az, blocks)
        yalmip('clear');
        perm = [blocks{:}];
        Pb = cellfun(@(ix) sdpvar(numel(ix)), blocks, 'UniformOutput', false);
        E  = eye(n);
        E  = E(perm, :);
        Pm = E' * blkdiag(Pb{:}) * E;
        dd = sdpvar(1);
        dgp = optimize([Pm >= 0, Pm <= eye(n), Az' * Pm + Pm * Az + dd * eye(n) <= 0], -dd, ops);
        if dgp.problem == 0 || dgp.problem == 4
            d = value(dd);
        else
            d = NaN;
        end
    end
end

function A = net_A(net, J)
A = net.Anet0;
for i = 1:numel(net.Anetq)
    A = A + net.Anetq{i} / J(i);
end
end
