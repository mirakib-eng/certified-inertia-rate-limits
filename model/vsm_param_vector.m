function pv = vsm_param_vector(pInv)
%VSM_PARAM_VECTOR  Control parameters of one inverter as a plain vector,
%   in the order vsm_control expects (a vector, not a struct, so the same
%   control law also runs inside a Simulink MATLAB Function block).
%
%   pv = [Pref Qref Vref K kq wf ww kpv kiv kpc kic Cf Lf kffi kffv Rv (Imax Tt)]'

Rv = 0;
if isfield(pInv, 'Rv')
    Rv = pInv.Rv;               % virtual resistance [pu] ([14]); 0 if not given
end
pv = [pInv.Pref; pInv.Qref; pInv.Vref; pInv.K; pInv.kq; pInv.wf; pInv.ww; ...
      pInv.kpv; pInv.kiv; pInv.kpc; pInv.kic; pInv.Cf; pInv.Lf; ...
      pInv.kffi; pInv.kffv; Rv];
% Review S03: current-reference limiter with back-calculation anti-windup,
% only when asked for (pInv.useLimiter = true). Entries 17-18: Imax [pu]
% and the anti-windup tracking time Tt [s] (default kpv/kiv).
if isfield(pInv, 'useLimiter') && isequal(pInv.useLimiter, true)
    Tt = pInv.kpv / pInv.kiv;
    if isfield(pInv, 'Tt') && ~isempty(pInv.Tt)
        Tt = pInv.Tt;
    end
    pv = [pv; pInv.Imax; Tt];
end
end
