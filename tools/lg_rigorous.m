function out = lg_rigorous(P, lay, x0, Jmin, Dv, r, T)
%LG_RIGOROUS  Rigorous Taylor-remainder constant of the nonlinear model on the
%   ball |xi| <= r around the equilibrium x0, for every J >= Jmin.
%
%   out = lg_rigorous(P, lay, x0, Jmin, Dv, r)
%
%   The model (vsm_nonlinear / subsystem_rhs / vsm_control, no current
%   limiter) is evaluated in "jet-bound" arithmetic: every signal u carries
%     v0  its value at x0,
%     g0  its exact gradient at x0 (1 x nx),
%     H   an upper bound of |d^2 u / ds^2| along every unit direction, over the ball.
%   Rules (all rigorous upper bounds):
%     linear map A*u        : v0 = A v0, g0 = A g0, H = |A| H
%     product a*b           : H = Va Hb + Vb Ha + 2 Ga Gb
%     sin(a), cos(a)        : H = Ha + Ga^2
%   with Va = |v0| + |g0| r + Ha r^2/2 (bound of |a| on the ball) and
%   Ga = |g0| + Ha r (bound of the directional slope on the ball).
%   Then, by Taylor's theorem along the segment x0 -> x0 + xi,
%     |f_j(x0 + xi) - f_j(x0) - grad f_j(x0) xi| <= H_j |xi|^2 / 2
%   so  |g(xi)| <= Lg |xi|^2  with  Lg = |H|_2 / 2.
%   J enters only as q = 1/J times the swing-equation bracket, so q = 1/Jmin
%   bounds every J in the box; D enters linearly (no effect on H).
%
%   With a coordinate matrix T (w = T xi, default I) the ball is |w| <= r
%   and the bound is on T g:  |T g| <= Lg |w|^2  (T = chol of a storage
%   matrix makes the ball match the level sets of V).
%
%   OUTPUT out.Lg, out.H (nx x 1), out.f0 (= f(x0), check), out.A0 (= the
%   Jacobian at x0 for q = 1/Jmin and Dv, check against finite differences)

n  = lay.nx;
wb = P.base.wb;
if nargin < 7 || isempty(T)
    T = eye(n);
end
x0 = x0(:);
Z  = @(m) struct('v0', zeros(m, 1), 'g0', zeros(m, n), 'H', zeros(m, 1));

% states
X = Z(n);
X.v0 = x0;
X.g0 = inv(T);                 % d x / d w

% network signals, two passes as network_signals
y = Z(lay.ny);
u = Z(lay.nu);
for pass = 1:2
    for k = 1:numel(lay.subs)
        s = lay.subs{k};
        [~, ys] = sub_rhs(s, jidx(X, s.ix), jidx(u, s.iu), k);
        y = jset(y, s.iy, ys);
    end
    u = jlin(lay.M, y);
end
F = Z(n);
for k = 1:numel(lay.subs)
    s = lay.subs{k};
    if s.nx > 0
        dx = sub_rhs(s, jidx(X, s.ix), jidx(u, s.iu), k);
        F = jset(F, s.ix, dx);
    end
end
FT = jlin(T, F);
out.H  = FT.H;
out.Lg = norm(FT.H) / 2;
out.f0 = F.v0;
out.A0 = F.g0;
out.r  = r;

% ------------------------------------------------------------------ model
    function [dx, yy] = sub_rhs(s, x, uu, k)
        switch s.kind
            case 'inv'
                [dx, yy] = inverter(s, x, uu);
            case 'line'
                wcom = jidx(uu, 5);
                ii = x;
                rhs = jadd(jadd(jidx(uu, 1:2), jneg(jidx(uu, 3:4))), jscale(-s.R, ii));
                rhs = jadd(rhs, jneg(jscale(s.L, jmulb(wcom, j2(ii)))));
                dx = jscale(wb / s.L, rhs);
                yy = ii;
            case 'zshunt'
                wcom = jidx(uu, 3);
                if s.nx > 0
                    iL = x;
                else
                    iL = Z(2);
                end
                yy = jscale(s.R, jadd(jidx(uu, 1:2), jneg(iL)));
                if s.nx > 0
                    rhs = jadd(jadd(yy, jscale(-s.Rs, iL)), jneg(jscale(s.L, jmulb(wcom, j2(iL)))));
                    dx = jscale(wb / s.L, rhs);
                else
                    dx = Z(0);
                end
            case 'yshunt'
                vb = jidx(uu, 1:2);
                wcom = jidx(uu, 3);
                if s.nx > 0
                    iL = x;
                else
                    iL = Z(2);
                end
                yy = jadd(jscale(1 / s.R, vb), iL);
                if s.nx > 0
                    rhs = jadd(jadd(vb, jscale(-s.Rs, iL)), jneg(jscale(s.L, jmulb(wcom, j2(iL)))));
                    dx = jscale(wb / s.L, rhs);
                else
                    dx = Z(0);
                end
            case 'znet'
                dx = Z(0);
                yy = jlin(s.Zr, jidx(uu, 1:numel(uu.v0) - 1));
            otherwise
                error('lg_rigorous: unknown subsystem %s', s.kind);
        end
    end

    function [dx, yy] = inverter(s, x, uu)
        if s.isRef
            d = Z(1);
            xs = jidx(x, 1:7);
            rr = jidx(x, 8:numel(x.v0));
        else
            d = jidx(x, 1);
            xs = jidx(x, 2:8);
            rr = jidx(x, 9:numel(x.v0));
        end
        iff = jidx(rr, 1:2);
        vc  = jidx(rr, 3:4);
        z   = jidx(rr, 5:6);
        cd = jcos(d);
        sd = jsin(d);
        uc = jidx(uu, 1:2);
        % io = Rd.' * u(1:2)
        io = jcat(jadd(jmul(cd, jidx(uc, 1)), jmul(sd, jidx(uc, 2))), ...
                  jadd(jneg(jmul(sd, jidx(uc, 1))), jmul(cd, jidx(uc, 2))));
        w = jidx(xs, 1);
        if s.isRef
            wcom = w;
        else
            wcom = jidx(uu, 3);
        end
        [dxs, vmref] = control(xs, vc, iff, io, 1 / Jmin(s.idx), Dv(s.idx), s.pv);
        pade = 1;
        if isfield(s, 'pade')
            pade = s.pade;
        end
        if pade == 2
            wz = jidx(rr, 7:8);
            dz = jcat(jscale(2 / s.Td, wz), ...
                      jscale(6 / s.Td, jadd(jadd(vmref, jneg(z)), jneg(wz))));
            vm = jadd(vmref, jscale(-2, wz));
        elseif pade == 1
            dz = jscale(2 / s.Td, jadd(vmref, jneg(z)));
            vm = jadd(jscale(2, z), jneg(vmref));
        else
            error('lg_rigorous: Pade cascade not supported');
        end
        dif = jadd(jadd(jadd(vm, jneg(vc)), jscale(-s.Rf, iff)), jneg(jscale(s.Lf, jmulb(w, j2(iff)))));
        dif = jscale(wb / s.Lf, dif);
        dvc = jadd(jadd(iff, jneg(io)), jneg(jscale(s.Cf, jmulb(w, j2(vc)))));
        dvc = jscale(wb / s.Cf, dvc);
        if s.isRef
            dx = jcat(dxs, dif, dvc, dz);
        else
            dx = jcat(jscale(wb, jadd(w, jneg(wcom))), dxs, dif, dvc, dz);
        end
        % y = [Rd * vc; w]
        yv = jcat(jadd(jmul(cd, jidx(vc, 1)), jneg(jmul(sd, jidx(vc, 2)))), ...
                  jadd(jmul(sd, jidx(vc, 1)), jmul(cd, jidx(vc, 2))));
        yy = jcat(yv, w);
    end

    function [dxs, vmref] = control(xs, vc, iff, io, q, D, pv)
        Pref = pv(1); Qref = pv(2); Vref = pv(3); K = pv(4); kq = pv(5);
        wf = pv(6); ww = pv(7); kpv = pv(8); kiv = pv(9); kpc = pv(10);
        kic = pv(11); Cf = pv(12); Lf = pv(13); kffi = pv(14); kffv = pv(15);
        Rv = 0;
        if numel(pv) >= 16
            Rv = pv(16);
        end
        if numel(pv) >= 18 && pv(17) > 0
            error('lg_rigorous: the current limiter is not covered (Omega stays below it)');
        end
        w = jidx(xs, 1);
        xw = jidx(xs, 2);
        qf = jidx(xs, 3);
        phi = jidx(xs, 4:5);
        gam = jidx(xs, 6:7);
        p = jadd(jmul(jidx(vc, 1), jidx(io, 1)), jmul(jidx(vc, 2), jidx(io, 2)));
        qm = jadd(jmul(jidx(vc, 2), jidx(io, 1)), jneg(jmul(jidx(vc, 1), jidx(io, 2))));
        vstar = jadd(jcat(jadd(jconst(Vref + kq * Qref), jscale(-kq, qf)), jconst(0)), jscale(-Rv, io));
        dphi = jadd(vstar, jneg(vc));
        iref = jadd(jadd(jadd(jscale(kpv, dphi), jscale(kiv, phi)), jscale(kffi, io)), ...
                    jscale(Cf, jmulb(w, j2(vc))));
        dgam = jadd(iref, jneg(iff));
        vmref = jadd(jadd(jadd(jscale(kpc, dgam), jscale(kic, gam)), jscale(kffv, vc)), ...
                     jscale(Lf, jmulb(w, j2(iff))));
        br = jadd(jadd(jadd(jconst(Pref + K), jneg(p)), jscale(-K, w)), jscale(-D, jadd(w, jneg(xw))));
        dw = jscale(q, br);
        dxw = jscale(ww, jadd(w, jneg(xw)));
        dqf = jscale(wf, jadd(qm, jneg(qf)));
        dxs = jcat(dw, dxw, dqf, dphi, dgam);
    end

% ------------------------------------------------------------ jet algebra
    function a = jconst(c)
        a = Z(numel(c));
        a.v0 = c(:);
    end
    function a = jidx(a, ix)
        a.v0 = a.v0(ix);
        a.g0 = a.g0(ix, :);
        a.H = a.H(ix);
    end
    function a = jset(a, ix, b)
        a.v0(ix) = b.v0;
        a.g0(ix, :) = b.g0;
        a.H(ix) = b.H;
    end
    function c = jcat(varargin)
        c = Z(0);
        for kk = 1:numel(varargin)
            c.v0 = [c.v0; varargin{kk}.v0];
            c.g0 = [c.g0; varargin{kk}.g0];
            c.H = [c.H; varargin{kk}.H];
        end
    end
    function c = jlin(A, a)
        c.v0 = A * a.v0;
        c.g0 = A * a.g0;
        c.H = abs(A) * a.H;
        c.v0 = full(c.v0);
        c.g0 = full(c.g0);
        c.H = full(c.H);
    end
    function c = jscale(k, a)
        c.v0 = k * a.v0;
        c.g0 = k * a.g0;
        c.H = abs(k) * a.H;
    end
    function c = jneg(a)
        c = jscale(-1, a);
    end
    function c = jadd(a, b)
        c.v0 = a.v0 + b.v0;
        c.g0 = a.g0 + b.g0;
        c.H = a.H + b.H;
    end
    function [V, G] = bnd(a)
        gn = sqrt(sum(a.g0 .^ 2, 2));
        V = abs(a.v0) + gn * r + a.H * r^2 / 2;
        G = gn + a.H * r;
    end
    function c = jmul(a, b)
        % elementwise product (a scalar jet broadcasts)
        [Va, Ga] = bnd(a);
        [Vb, Gb] = bnd(b);
        c.v0 = a.v0 .* b.v0;
        c.g0 = a.v0 .* b.g0 + b.v0 .* a.g0;
        c.H = Va .* b.H + Vb .* a.H + 2 * Ga .* Gb;
    end
    function c = jmulb(w, a)
        % scalar jet w times vector jet a
        c = jmul(jcat(w, w), a);
        if numel(a.v0) ~= 2
            error('jmulb: vector of length 2 expected');
        end
    end
    function c = j2(a)
        % J2 * a = [-a_q; a_d]
        c = jcat(jneg(jidx(a, 2)), jidx(a, 1));
    end
    function c = jsin(a)
        [~, G] = bnd(a);
        c.v0 = sin(a.v0);
        c.g0 = cos(a.v0) .* a.g0;
        c.H = a.H + G .^ 2;
    end
    function c = jcos(a)
        [~, G] = bnd(a);
        c.v0 = cos(a.v0);
        c.g0 = -sin(a.v0) .* a.g0;
        c.H = a.H + G .^ 2;
    end
end
