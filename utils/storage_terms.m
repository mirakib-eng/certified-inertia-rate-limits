function [Pk, Qk, F] = storage_terms(cfg, net, n, nInv)
%STORAGE_TERMS  J-coefficients P_i of the storage P(J) = P0 + sum J_i P_i,
%   and slack matrices Q_i for the rate term, as YALMIP variables.
%
%   [Pk, Qk, F] = storage_terms(cfg, net, n, nInv)
%
%   cfg.central.PkStructure  'full'  : P_i is a full n x n matrix
%                            'block' : P_i only acts on the states of
%                                      inverter i (kinetic-energy form,
%                                      J_i * omega_i^2); far fewer variables
%                            'auto'  : 'block' for 3 or more inverters
%   cfg.central.rateSlack    true    : the rate term sum_i v_i P_i, |v_i| <= gamma_i,
%                                      is bounded by sum_i gamma_i Q_i with
%                                      Q_i >= P_i and Q_i >= -P_i (F holds these),
%                                      i.e. ONE LMI per grid point instead of 2^nInv
%                            false   : the caller enumerates the 2^nInv sign corners
%                            'auto'  : true for 3 or more inverters
%   Qk is {} when no slack is used. Scaled coordinates are diagonal, so
%   the block structure is the same in scaled and physical coordinates.

struct_ = cfg.central.PkStructure;
if strcmp(struct_, 'auto')
    if nInv >= 3
        struct_ = 'block';
    else
        struct_ = 'full';
    end
end
slack = cfg.central.rateSlack;
if ischar(slack)
    slack = nInv >= 3;
end

Pk = cell(1, nInv);
Qk = {};
F  = [];
if slack
    Qk = cell(1, nInv);
end
for i = 1:nInv
    if strcmp(struct_, 'block')
        ix = net.lay.subs{i}.ix;
        E  = zeros(numel(ix), n);
        E(:, ix) = eye(numel(ix));
        S  = sdpvar(numel(ix));
        Pk{i} = E' * S * E;
        if slack
            Qs = sdpvar(numel(ix));
            Qk{i} = E' * Qs * E;
            F = [F, Qs - S >= 0, Qs + S >= 0]; %#ok<AGROW>
        end
    else
        Pk{i} = sdpvar(n);
        if slack
            Qk{i} = sdpvar(n);
            F = [F, Qk{i} - Pk{i} >= 0, Qk{i} + Pk{i} >= 0]; %#ok<AGROW>
        end
    end
end
end
