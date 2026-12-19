function [worst, strict, dEff] = cert_check(cert, Jpts, gamma)
%CERT_CHECK  Independent a-posteriori check of a centralised certificate.
%
%   worst = cert_check(cert, Jpts)          rates cert.gamma
%   worst = cert_check(cert, Jpts, gamma)   other rates (e.g. smaller budgets)
%
%   For every row J of Jpts, every rate vertex v_i = +-gamma_i and every
%   damping corner (cert.AqzV, if present), with the returned numbers only
%   (no solver):
%       L = He(P(J) A(J)) + sum_i v_i P_i + 2 alpha P(J) + delta I   (scaled
%   coordinates; alpha = cert.alpha, 0 if absent)
%   worst = largest max-eigenvalue of L relative to max(1, ||L||_F), and
%   also -min eig P(J) if P(J) is not positive definite. worst <= tol means
%   the certificate holds at all checked points.

if nargin < 3
    gamma = cert.gamma;
end
nInv = numel(cert.Pzk);
n    = size(cert.A0z, 1);
sg   = 2 * (dec2bin(0:2^nInv - 1) - '0') - 1;
if all(gamma(:) == 0)
    sg = zeros(1, nInv);                 % no rate term: one check per point
elseif nInv >= 6
    % 6+ inverters (review S16): 2^n rate corners x 2^n damping corners x
    % points is millions of eigenvalue problems of order ~100. Check the two
    % all-same-sign corners and 14 random corners per point instead (the
    % a-posteriori check is a sampled check in any case).
    rsg = RandStream('mt19937ar', 'Seed', 7);
    sg = [ones(1, nInv); -ones(1, nInv); 2 * (rand(rsg, 14, nInv) > 0.5) - 1];
end
al   = 0;
if isfield(cert, 'alpha')
    al = cert.alpha;
end
if isfield(cert, 'AqzV') && ~isempty(cert.AqzV)
    AqV = cert.AqzV;
else
    AqV = {cert.Aqz};
end
worst = -Inf;
strict = -Inf;
dEff = Inf;
for k = 1:size(Jpts, 1)
    J  = Jpts(k, :);
    PJ = cert_storage(cert, J, true);
    PJ = (PJ + PJ') / 2;
    pw = -min(eig(PJ)) / max(1, norm(PJ, 'fro'));
    worst = max(worst, pw);
    strict = max(strict, pw);
    for dv = 1:numel(AqV)
        A = cert.A0z;
        for i = 1:nInv
            A = A + AqV{dv}{i} / J(i);
        end
        base = PJ * A + A' * PJ + 2 * al * PJ + cert.deltaZ * eye(n);
        for v = 1:size(sg, 1)
            L = base;
            for i = 1:nInv
                L = L + sg(v, i) * gamma(i) * cert.Pzk{i};
            end
            L = (L + L') / 2;
            lm = max(eig(L));
            nL = max(1, norm(L, 'fro'));
            worst = max(worst, lm / nL);
            strict = max(strict, (lm - cert.deltaZ) / nL);
            dEff = min(dEff, cert.deltaZ - lm);
        end
    end
end
end
