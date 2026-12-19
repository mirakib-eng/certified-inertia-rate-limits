function [axes_, pts] = cert_grid(cfg, Jb)
%CERT_GRID  J grid on which the gridded certificates are imposed.
%
%   [axes_, pts] = cert_grid(cfg, Jb)
%
%   Jb  nInv x 2 box. axes_{i}: grid values of J_i; pts: all combinations.
%   1-2 inverters: cfg.central.nGrid points per J, evenly spaced (as before).
%   3:             cfg.central.nGridMany points per J, LOG-spaced (4 or more
%                  inverters: cfg.central.nGridLarge): A(J) is
%                  affine in 1/J and changes fastest at small J, so evenly
%                  spaced points leave a gap there in which a certificate
%                  can fail (found on the CIGRE case).

nInv = size(Jb, 1);
axes_ = cell(1, nInv);
sparseFrom = 6;
if isfield(cfg.central, 'sparseFrom')
    sparseFrom = cfg.central.sparseFrom;
end
if nInv >= sparseFrom
    % 6 or more inverters (review S16): a full 3^n grid is too large for the
    % SDP (729 LMIs of order 107 for 6 inverters failed). Use the all-low
    % and all-high corners, the centre and the 2n axial points (one J at an
    % end, the others at the geometric middle); the unseen-point check decides.
    lo = Jb(:, 1)';
    hi = Jb(:, 2)';
    mid = sqrt(lo .* hi);
    % (the 2^n corners ran a 16 GB PC out of memory for 6 inverters, so
    % only the two extreme corners are kept)
    pts = [lo; hi; mid];
    for i = 1:nInv
        for e = [lo(i), hi(i)]
            q = mid;
            q(i) = e;
            pts = [pts; q]; %#ok<AGROW>
        end
    end
    for i = 1:nInv
        axes_{i} = [lo(i), mid(i), hi(i)];
    end
    return
end
for i = 1:nInv
    if nInv <= 2
        axes_{i} = linspace(Jb(i, 1), Jb(i, 2), cfg.central.nGrid);
    else        % 3+ inverters (nGridMany was used for 3 until the 53-state model)
        axes_{i} = logspace(log10(Jb(i, 1)), log10(Jb(i, 2)), cfg.central.nGridLarge);
    end
end
G = cell(1, nInv);
[G{:}] = ndgrid(axes_{:});
pts = zeros(numel(G{1}), nInv);
for i = 1:nInv
    pts(:, i) = G{i}(:);
end
end
