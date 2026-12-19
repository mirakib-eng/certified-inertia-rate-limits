function [Rp, Rs, X] = load_branches(ld)
%LOAD_BRANCHES  Element values of one load [pu].
%
%   [Rp, Rs, X] = load_branches(ld)
%
%   The load is a resistor Rp in parallel with an inductive branch Rs + jX
%   (X/Rs = ld.XR), sized so that it draws ld.P + j*ld.Q at 1 pu voltage.
%   With ld.Q = 0 there is no inductive branch (X = Inf).

if ld.Q > 0
    Rs = ld.XR / (ld.Q * (1 + ld.XR^2));
    X  = ld.XR * Rs;
    gp = ld.P - ld.Q / ld.XR;
else
    Rs = 0;
    X  = Inf;
    gp = ld.P;
end
if gp <= 0
    error('GFM:load', 'Load at bus %d: P is too small for its Q and X/R (P must exceed Q/XR).', ld.bus);
end
Rp = 1 / gp;
end
