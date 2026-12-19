function [pass, msg] = check_success(cfg, P, R)
%CHECK_SUCCESS  Success criteria of the Minimum Deliverable (Section 9.4).
%
%   1. the threat is confirmed                         (Gate G1)
%   2. a J-certificate meets Gate G2
%   3. Theorem 2 holds with a computed region Omega    (Gate G3)
%   4. in EMT, no attack destabilises the defended system inside Omega,
%      while at least one destabilises an undefended baseline
%   5. Theorem 3 is certified and verified, and no simulated peak
%      exceeds the certified bound
%
%   Criterion 1 is also met by a well-documented negative result; this
%   check only tests the positive case. main_run_all reports
%   NOT_EVALUATED instead of PASS if any phase is placeholder data or did
%   not pass.

c1 = gate_G1(cfg, P, R);
c2 = gate_G2(cfg, P, R);
c3 = gate_G3(cfg, P, R);
B  = R.phase5.layers.B;
c4 = B.defendedAllStable && B.undefendedAnyUnstable;
pf = R.phase3.perf;
c5 = pf.feasible && pf.verified && B.maxPeakRatio <= 1;

pass = c1 && c2 && c3 && c4 && c5;
yn   = @(x) tf_text(x, 'yes', 'no');
msg  = sprintf(['(1) threat confirmed: %s | (2) G2: %s | (3) Theorem 2 + Omega: %s | ' ...
                '(4) attacks blocked, baseline broken: %s | (5) peaks within Theorem 3: %s'], ...
               yn(c1), yn(c2), yn(c3), yn(c4), yn(c5));
end
