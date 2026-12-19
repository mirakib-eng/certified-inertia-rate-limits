function [xbest, fbest, nEval] = cmaes_min(fun, x0, sigma0, lb, ub, maxEval, rs)
%CMAES_MIN  Minimal CMA-ES (Hansen) with box bounds by clipping.
%
%   [xbest, fbest, nEval] = cmaes_min(fun, x0, sigma0, lb, ub, maxEval, rs)
%
%   rs is a RandStream, so every run is reproducible from its seed.

n      = numel(x0);
xmean  = x0(:);
sigma  = sigma0;
lambda = 4 + floor(3 * log(n));
mu     = floor(lambda / 2);
w      = log(mu + 0.5) - log(1:mu)';
w      = w / sum(w);
mueff  = 1 / sum(w.^2);
cc = (4 + mueff/n) / (n + 4 + 2*mueff/n);
cs = (mueff + 2) / (n + mueff + 5);
c1 = 2 / ((n + 1.3)^2 + mueff);
cmu = min(1 - c1, 2 * (mueff - 2 + 1/mueff) / ((n + 2)^2 + mueff));
damps = 1 + 2 * max(0, sqrt((mueff - 1) / (n + 1)) - 1) + cs;
pc = zeros(n, 1);  ps = zeros(n, 1);
B = eye(n);  Dg = ones(n, 1);  C = eye(n);  invsqrtC = eye(n);
chiN = sqrt(n) * (1 - 1/(4*n) + 1/(21*n^2));
lb = lb(:);  ub = ub(:);
clip = @(x) min(max(x, lb), ub);

xbest = clip(xmean);
fbest = fun(xbest);
nEval = 1;
while nEval + lambda <= maxEval
    arz = randn(rs, n, lambda);
    arx = xmean + sigma * (B * (Dg .* arz));
    fit = zeros(1, lambda);
    for k = 1:lambda
        arx(:, k) = clip(arx(:, k));
        fit(k) = fun(arx(:, k));
    end
    nEval = nEval + lambda;
    [fit, idx] = sort(fit);
    if fit(1) < fbest
        fbest = fit(1);
        xbest = arx(:, idx(1));
    end
    xold  = xmean;
    xmean = arx(:, idx(1:mu)) * w;
    ps = (1 - cs) * ps + sqrt(cs * (2 - cs) * mueff) * invsqrtC * (xmean - xold) / sigma;
    hsig = norm(ps) / sqrt(1 - (1 - cs)^(2 * nEval / lambda)) / chiN < 1.4 + 2/(n + 1);
    pc = (1 - cc) * pc + hsig * sqrt(cc * (2 - cc) * mueff) * (xmean - xold) / sigma;
    artmp = (arx(:, idx(1:mu)) - xold) / sigma;
    C = (1 - c1 - cmu) * C + c1 * (pc * pc' + (1 - hsig) * cc * (2 - cc) * C) ...
        + cmu * artmp * diag(w) * artmp';
    sigma = sigma * exp((cs / damps) * (norm(ps) / chiN - 1));
    C = triu(C) + triu(C, 1)';
    [B, Dm] = eig(C);
    Dg = sqrt(max(diag(Dm), 1e-20));
    invsqrtC = B * diag(1 ./ Dg) * B';
    if sigma * max(Dg) < 1e-8
        break
    end
end
end
