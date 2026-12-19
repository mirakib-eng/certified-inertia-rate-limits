function F = box_psd(M0, Ml, Mq, a, b)
%BOX_PSD  YALMIP constraints for  M(c) >= 0  for every c in a box.
%
%   F = box_psd(M0, Ml, Mq, a, b)
%
%   M(c) = M0 + sum_i c_i Ml{i} + sum_{i,k} c_i c_k Mq{i,k},  a <= c <= b
%   (all symmetric; Mq{i,k} = Mq{k,i}; Ml = {} and Mq = {} allowed).
%
%   Sum-of-squares certificate with the box constraints
%   g_j(c) = (c_j - a_j)(b_j - c_j) >= 0 (Putinar / S-procedure):
%       M(c) - sum_j g_j(c) S_j = Z' G Z,   Z = [I; c_1 I; ...; c_N I],
%       G >= 0,  S_j >= 0,
%   with free skew-symmetric slack blocks in G (the usual Gram freedom).
%   For one parameter (N = 1) this is the classical matrix Lukacs
%   representation of a quadratic matrix polynomial on an interval.

N = numel(Ml);
n = size(M0, 1);
F = [];
if N == 0
    F = [M0 >= 0];
    return
end
S = cell(1, N);
for j = 1:N
    S{j} = sdpvar(n, n);
    F = [F, S{j} >= 0]; %#ok<AGROW>
end

G = cell(N + 1);
G00 = M0;
for j = 1:N
    G00 = G00 + a(j) * b(j) * S{j};
end
G{1, 1} = G00;
for i = 1:N
    G{1, i+1} = 0.5 * (Ml{i} - (a(i) + b(i)) * S{i}) + skew(n);
    G{i+1, 1} = G{1, i+1}';
end
for i = 1:N
    for k = i:N
        if isempty(Mq)
            Q = zeros(n);
        else
            Q = Mq{i, k};
        end
        if i == k
            G{i+1, i+1} = Q + S{i};
        else
            G{i+1, k+1} = Q + skew(n);
            G{k+1, i+1} = G{i+1, k+1}';
        end
    end
end

Gbig = [];
for r = 1:N + 1
    row = [];
    for c = 1:N + 1
        row = [row, G{r, c}]; %#ok<AGROW>
    end
    Gbig = [Gbig; row]; %#ok<AGROW>
end
F = [F, Gbig >= 0];
end

function W = skew(n)
% Free skew-symmetric slack (zero for 1 x 1 blocks).
if n > 1
    W = sdpvar(n, n, 'skew');
else
    W = 0;
end
end
