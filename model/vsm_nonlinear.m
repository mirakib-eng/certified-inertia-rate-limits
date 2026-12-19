function dx = vsm_nonlinear(t, x, c, P, lay)
%VSM_NONLINEAR  Nonlinear averaged dq model of the whole microgrid.
%
%   dx = vsm_nonlinear(t, x, c, P)
%   dx = vsm_nonlinear(t, x, c, P, lay)      faster: pass network_layout(P)
%
%   x    state vector, ordered as lay.stateNames
%   c    nInv x 2 matrix [J D], or a function handle t -> [J D], so attack
%        trajectories J(t) can be simulated, e.g. with ode15s
%   The common dq frame rotates with inverter 1 (angle reference).
%
%   USED BY  equilibrium, build_network (Jacobians), region_omega
%            (Taylor remainder), attack_search (nonlinear replay).

if nargin < 5 || isempty(lay)
    lay = network_layout(P);
end
if isa(c, 'function_handle')
    c = c(t);
end
wb = P.base.wb;
x  = x(:);
[~, u] = network_signals(lay, x, c, wb);
dx = zeros(lay.nx, 1);
for k = 1:numel(lay.subs)
    s = lay.subs{k};
    dx(s.ix) = subsystem_rhs(s, x(s.ix), u(s.iu), subsystem_c(s, c), wb);
end
end
