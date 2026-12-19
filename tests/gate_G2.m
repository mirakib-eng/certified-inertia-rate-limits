function [pass, msg] = gate_G2(cfg, P, R) %#ok<INUSL>
%GATE_G2  Gate G2 (end of W5): the rate LMI reproduces the rule of [16] on
%   the swing model, the centralised network certificate is verified
%   (solver check and independent unseen-point check), and every certified
%   J-rate is at least the rate needed by legitimate schemes (Dataset D4).
%   The decentralisation test is reported (RQ3 result) but does not gate:
%   the design is "centralised, enforced locally" (Table 16 fallback).

k   = R.phase2.kasis;
c   = R.phase2.cert;
d   = R.phase2.decentral;
g   = R.phase2.gammaCert(:)';
req = P.gammaReq(:)';

pass = k.pass && c.verified && R.phase2.certDeploy.verified && all(g >= req);
msg  = sprintf(['Kasis rule recovered: %s; network certificate verified: %s ' ...
                '(unseen check %.1e), deployed certificate verified: %s; certified J-rates %s vs required %s | ' ...
                'decentralised certificate exists: %s (proof of non-existence verified: %s)'], ...
               tf_text(k.pass, 'yes', 'no'), tf_text(c.verified, 'yes', 'no'), c.worstCheck, ...
               tf_text(R.phase2.certDeploy.verified, 'yes', 'no'), ...
               mat2str(g, 3), mat2str(req, 3), tf_text(d.exists, 'yes', 'no'), ...
               tf_text(d.proven, 'yes', 'no'));
end
