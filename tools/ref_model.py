"""Python reference implementation of the Step 1 model (mirrors the MATLAB code).

Used to (1) check that the equations and example parameters give a sensible,
stable equilibrium, and (2) produce reference numbers for tests/test_model.m.
"""
import json
import sys
import numpy as np
from scipy.optimize import fsolve

WB = 2 * np.pi * 50.0
J2 = np.array([[0.0, -1.0], [1.0, 0.0]])


def rot(d):
    c, s = np.cos(d), np.sin(d)
    return np.array([[c, -s], [s, c]])


# ----------------------------------------------------------------- parameters
def params_2inv():
    tpl = dict(Jbox=[1.0, 10.0], J0=4.0, D=5.0, K=20.0, ww=2.0, Pref=0.4, Qref=0.0,
               Vref=1.0, kq=0.05, wf=2 * np.pi * 5, Lf=0.08, Rf=0.003, Cf=0.074,
               kpv=0.59, kiv=736.0, kpc=1.27, kic=14.3, Td=1.5e-4, kffi=1.0, kffv=1.0)
    P = dict(inv=[dict(tpl, Pref=0.5), dict(tpl, Pref=0.3)], invBus=[1, 2], nBus=3, rN=100.0,
             lines=[dict(frm=1, to=3, R=0.03, L=0.15), dict(frm=2, to=3, R=0.03, L=0.15)],
             loads=[dict(bus=3, P=0.8, Q=0.2, XR=10.0)], wb=WB)
    return P


def pv_of(p):
    return np.array([p['Pref'], p['Qref'], p['Vref'], p['K'], p['kq'], p['wf'], p['ww'],
                     p['kpv'], p['kiv'], p['kpc'], p['kic'], p['Cf'], p['Lf'],
                     p['kffi'], p['kffv'], p.get('Rv', 0.0)])


# ------------------------------------------------------------- control law
def vsm_control(xs, vc, iff, io, q, D, pv):
    Pref, Qref, Vref, K, kq, wf, ww, kpv, kiv, kpc, kic, Cf, Lf, kffi, kffv, Rv = pv
    w, xw, qf = xs[0], xs[1], xs[2]
    phi, gam = xs[3:5], xs[5:7]
    p = vc @ io
    qq = vc[1] * io[0] - vc[0] * io[1]
    vstar = np.array([Vref - kq * (qf - Qref), 0.0]) - Rv * io
    dphi = vstar - vc
    iref = kpv * dphi + kiv * phi + kffi * io + w * Cf * (J2 @ vc)
    dgam = iref - iff
    vmref = kpc * dgam + kic * gam + kffv * vc + w * Lf * (J2 @ iff)
    dw = q * (Pref - p - K * (w - 1.0) - D * (w - xw))
    dxw = ww * (w - xw)
    dqf = wf * (qq - qf)
    return np.concatenate([[dw, dxw, dqf], dphi, dgam]), vmref


# -------------------------------------------------------------- subsystems
def load_branches(ld):
    """Parallel R  ||  (Rs + jX) drawing P + jQ at V = 1 pu, with X/Rs = XR."""
    P, Q, XR = ld['P'], ld['Q'], ld['XR']
    if Q > 0:
        Rs = XR / (Q * (1 + XR ** 2)); X = XR * Rs
        gp = P - Q / XR
    else:
        Rs = 0.0; X = np.inf; gp = P
    assert gp > 0, 'load P too small for its Q and X/R'
    return 1.0 / gp, Rs, X

def static_Z(P, st):
    """Kron-reduced impedance (real 2x2-block form) of the static network at nominal frequency."""
    nodes = list(st['nodes']); keep = list(st['keep'])
    idx = {b: k for k, b in enumerate(nodes)}
    Y = np.zeros((len(nodes), len(nodes)), dtype=complex)
    for ln in P['lines']:
        if ln['frm'] in idx and ln['to'] in idx:
            y = 1.0 / (ln['R'] + 1j * ln['L'])
            a, b = idx[ln['frm']], idx[ln['to']]
            Y[a, a] += y; Y[b, b] += y; Y[a, b] -= y; Y[b, a] -= y
    for ld in P['loads']:
        if ld['bus'] in idx:
            Rp, Rs, X = load_branches(ld)
            y = 1.0 / Rp + (1.0 / (Rs + 1j * X) if ld['Q'] > 0 else 0.0)
            Y[idx[ld['bus']], idx[ld['bus']]] += y
    K = [idx[b] for b in keep]
    E = [k for k in range(len(nodes)) if k not in K]
    Yr = Y[np.ix_(K, K)] - Y[np.ix_(K, E)] @ np.linalg.solve(Y[np.ix_(E, E)], Y[np.ix_(E, K)])
    Z = np.linalg.inv(Yr)
    Zr = np.zeros((2 * len(K), 2 * len(K)))
    for a in range(len(K)):
        for b in range(len(K)):
            z = Z[a, b]
            Zr[2 * a:2 * a + 2, 2 * b:2 * b + 2] = [[z.real, -z.imag], [z.imag, z.real]]
    return Zr


def layout(P):
    subs = []
    nInv = len(P['inv'])
    invAt = {b: i for i, b in enumerate(P['invBus'])}
    loadAt = {ld['bus']: ld for ld in P['loads']}
    for i, p in enumerate(P['inv']):
        isRef = (i == 0)
        pade = int(p.get('padeOrder', 1))          # delay model: Pade order 1 or 2
        nx = (13 if isRef else 14) + (2 if pade == 2 else 0)
        subs.append(dict(kind='inv', idx=i, isRef=isRef, nx=nx, nu=3, ny=3, pv=pv_of(p),
                         Td=p['Td'], pade=pade, Lf=p['Lf'], Rf=p['Rf'], Cf=p['Cf'],
                         bus=P['invBus'][i]))
    st = P.get('static')                       # static (Kron-reduced) cable network
    stNodes = set(st['nodes']) if st else set()
    for l, ln in enumerate(P['lines']):
        if ln['frm'] in stNodes and ln['to'] in stNodes:
            continue                               # cable inside the static network
        subs.append(dict(kind='line', idx=l, nx=2, nu=5, ny=2, R=ln['R'], L=ln['L'],
                         frm=ln['frm'], to=ln['to']))
    if st:
        keep = list(st['keep'])
        subs.append(dict(kind='znet', buses=keep, nx=0, nu=2 * len(keep) + 1, ny=2 * len(keep),
                         Zr=static_Z(P, st)))
    for b in range(1, P['nBus'] + 1):
        if b in stNodes:
            continue
        ld = loadAt.get(b)
        kind = 'yshunt' if b in invAt else 'zshunt'
        if ld is not None:
            Rp, Rs, X = load_branches(ld)
            hasL = ld['Q'] > 0
            subs.append(dict(kind=kind, bus=b, nx=2 if hasL else 0, nu=3, ny=2,
                             R=Rp, Rs=Rs, L=X))
        elif kind == 'zshunt':
            subs.append(dict(kind='zshunt', bus=b, nx=0, nu=3, ny=2, R=P['rN'], Rs=0.0, L=np.inf))
    # index ranges
    xo = uo = yo = 0
    for s in subs:
        s['ix'] = np.arange(xo, xo + s['nx']); xo += s['nx']
        s['iu'] = np.arange(uo, uo + s['nu']); uo += s['nu']
        s['iy'] = np.arange(yo, yo + s['ny']); yo += s['ny']
    nx, nu, ny = xo, uo, yo
    # bus voltage source: inverter output rows or zshunt output rows
    busV = {}
    for s in subs:
        if s['kind'] == 'inv':
            busV[s['bus']] = s['iy'][0:2]
        if s['kind'] == 'zshunt':
            busV[s['bus']] = s['iy'][0:2]
        if s['kind'] == 'znet':
            for j, b in enumerate(s['buses']):
                busV[b] = s['iy'][2 * j:2 * j + 2]
    wcom = subs[0]['iy'][2]
    M = np.zeros((nu, ny))
    I2 = np.eye(2)
    lines = [s for s in subs if s['kind'] == 'line']
    for s in subs:
        if s['kind'] == 'inv':
            for ln in lines:
                if ln['frm'] == s['bus']:
                    M[np.ix_(s['iu'][0:2], ln['iy'])] += I2
                if ln['to'] == s['bus']:
                    M[np.ix_(s['iu'][0:2], ln['iy'])] -= I2
            for t in subs:
                if t['kind'] == 'yshunt' and t['bus'] == s['bus']:
                    M[np.ix_(s['iu'][0:2], t['iy'])] += I2
            M[s['iu'][2], wcom] = 1.0
        elif s['kind'] == 'line':
            M[np.ix_(s['iu'][0:2], busV[s['frm']])] += I2
            M[np.ix_(s['iu'][2:4], busV[s['to']])] += I2
            M[s['iu'][4], wcom] = 1.0
        elif s['kind'] == 'zshunt':
            for ln in lines:
                if ln['to'] == s['bus']:
                    M[np.ix_(s['iu'][0:2], ln['iy'])] += I2
                if ln['frm'] == s['bus']:
                    M[np.ix_(s['iu'][0:2], ln['iy'])] -= I2
            M[s['iu'][2], wcom] = 1.0
        elif s['kind'] == 'yshunt':
            M[np.ix_(s['iu'][0:2], busV[s['bus']])] += I2
            M[s['iu'][2], wcom] = 1.0
        elif s['kind'] == 'znet':
            for j, b in enumerate(s['buses']):
                rows = s['iu'][2 * j:2 * j + 2]
                for ln in lines:
                    if ln['to'] == b:
                        M[np.ix_(rows, ln['iy'])] += I2
                    if ln['frm'] == b:
                        M[np.ix_(rows, ln['iy'])] -= I2
            M[s['iu'][-1], wcom] = 1.0
    return dict(subs=subs, nx=nx, nu=nu, ny=ny, M=M, nInv=nInv)


def sub_rhs(s, x, u, c, wb=WB):
    """Return dx, y of one subsystem. c = (q, D) for inverters."""
    k = s['kind']
    if k == 'inv':
        q, D = c
        if s['isRef']:
            d = 0.0; xs = x[0:7]; rest = x[7:]
        else:
            d = x[0]; xs = x[1:8]; rest = x[8:]
        iff, vc, z = rest[0:2], rest[2:4], rest[4:6]
        wz = rest[6:8] if s.get('pade', 1) == 2 else None
        R = rot(d)
        io = R.T @ u[0:2]
        w = xs[0]
        wcom = w if s['isRef'] else u[2]
        dxs, vmref = vsm_control(xs, vc, iff, io, q, D, s['pv'])
        Td = s['Td']
        if wz is None:                  # first-order Pade
            dz = (2.0 / Td) * (vmref - z)
            vm = 2.0 * z - vmref
        else:                           # second-order Pade: z -> vmref, wz -> 0 in steady state
            dz = np.concatenate([(2.0 / Td) * wz, (6.0 / Td) * (vmref - z - wz)])
            vm = vmref - 2.0 * wz
        dif = (wb / s['Lf']) * (vm - vc - s['Rf'] * iff - w * s['Lf'] * (J2 @ iff))
        dvc = (wb / s['Cf']) * (iff - io - w * s['Cf'] * (J2 @ vc))
        parts = [] if s['isRef'] else [np.array([wb * (w - wcom)])]
        dx = np.concatenate(parts + [dxs, dif, dvc, dz])
        y = np.concatenate([R @ vc, [w]])
        return dx, y
    if k == 'line':
        i = x
        vf, vt, wcom = u[0:2], u[2:4], u[4]
        di = (wb / s['L']) * (vf - vt - s['R'] * i - wcom * s['L'] * (J2 @ i))
        return di, i.copy()
    if k == 'zshunt':
        iinj, wcom = u[0:2], u[2]
        iL = x if s['nx'] else np.zeros(2)
        vb = s['R'] * (iinj - iL)
        dx = (wb / s['L']) * (vb - s['Rs'] * iL - wcom * s['L'] * (J2 @ iL)) if s['nx'] else np.zeros(0)
        return dx, vb
    if k == 'znet':
        return np.zeros(0), s['Zr'] @ u[:-1]
    if k == 'yshunt':
        vb, wcom = u[0:2], u[2]
        iL = x if s['nx'] else np.zeros(2)
        dx = (wb / s['L']) * (vb - s['Rs'] * iL - wcom * s['L'] * (J2 @ iL)) if s['nx'] else np.zeros(0)
        return dx, vb / s['R'] + iL
    raise ValueError(k)


def outputs_and_inputs(lay, x, C):
    subs, M = lay['subs'], lay['M']
    y = np.zeros(lay['ny'])
    u = np.zeros(lay['nu'])
    for _ in range(2):   # two passes are exact (shunt inputs never depend on shunt outputs)
        for s in subs:
            c = C[s['idx']] if s['kind'] == 'inv' else None
            _, ys = sub_rhs(s, x[s['ix']], u[s['iu']], c)
            y[s['iy']] = ys
        u = M @ y
    return y, u


def network_rhs(lay, x, C):
    y, u = outputs_and_inputs(lay, x, C)
    dx = np.zeros(lay['nx'])
    for s in lay['subs']:
        c = C[s['idx']] if s['kind'] == 'inv' else None
        dxs, _ = sub_rhs(s, x[s['ix']], u[s['iu']], c)
        dx[s['ix']] = dxs
    return dx


def numjac(f, x0, h=1e-6):
    f0 = f(x0)
    J = np.zeros((len(f0), len(x0)))
    for k in range(len(x0)):
        step = h * max(1.0, abs(x0[k]))
        e = np.zeros(len(x0)); e[k] = step
        J[:, k] = (f(x0 + e) - f(x0 - e)) / (2 * step)
    return J


def initial_guess(lay):
    x = np.zeros(lay['nx'])
    for s in lay['subs']:
        if s['kind'] == 'inv':
            o = 0 if s['isRef'] else 1
            x[s['ix'][o + 0]] = 1.0      # omega
            x[s['ix'][o + 1]] = 1.0      # xw
            x[s['ix'][o + 9]] = 1.0      # vcd
            # phi_d so that iref ~ load share: rough
    return x


def solve_eq(lay, C, x0=None):
    if x0 is None:
        x0 = initial_guess(lay)
    f = lambda x: network_rhs(lay, x, C) / np.maximum(1.0, 1.0)
    sol, info, ier, msg = fsolve(f, x0, full_output=True, xtol=1e-14, maxfev=20000)
    res = np.max(np.abs(network_rhs(lay, sol, C)))
    return sol, res, ier, msg


def main():
    P = params_2inv()
    lay = layout(P)
    C = [(1.0 / p['J0'], p['D']) for p in P['inv']]
    xs, res, ier, msg = solve_eq(lay, C)
    print('equilibrium residual', res, 'ier', ier, msg)
    subs = lay['subs']
    inv1 = subs[0]
    w = xs[inv1['ix'][0]]
    print('omega*', w, 'f* Hz', 50 * w)
    y, u = outputs_and_inputs(lay, xs, C)
    for s in subs:
        if s['kind'] == 'inv':
            o = 0 if s['isRef'] else 1
            vc = xs[s['ix'][o + 9:o + 11]]
            io = rot(0 if s['isRef'] else xs[s['ix'][0]]).T @ u[s['iu'][0:2]]
            p = vc @ io; qq = vc[1] * io[0] - vc[0] * io[1]
            print(f"inv{s['idx']+1}: P={p:.4f} Q={qq:.4f} |V|={np.linalg.norm(vc):.4f}"
                  + ('' if s['isRef'] else f" delta={xs[s['ix'][0]]:.4f} rad"))
        if s['kind'] == 'zshunt':
            print(f"bus{s['bus']}: |V|={np.linalg.norm(y[s['iy']]):.4f}")
    # Prop 1
    rng = np.random.default_rng(1)
    err = 0
    for _ in range(5):
        Cr = [(1.0 / rng.uniform(*p['Jbox']), rng.uniform(5, 40)) for p in P['inv']]
        xr, r2, _, _ = solve_eq(lay, Cr)
        err = max(err, np.max(np.abs(xr - xs)))
    print('Prop 1 max equilibrium change', err)
    # Jacobians and affine split
    f0 = lambda x: network_rhs(lay, x, [(0.0, p['D']) for p in P['inv']])
    A0 = numjac(f0, xs)
    Aq = []
    for i, p in enumerate(P['inv']):
        Ci = [(1.0 if k == i else 0.0, pp['D']) for k, pp in enumerate(P['inv'])]
        Aq.append(numjac(lambda x: network_rhs(lay, x, Ci), xs) - A0)
    Anom = A0 + sum(C[i][0] * Aq[i] for i in range(len(Aq)))
    Adirect = numjac(lambda x: network_rhs(lay, x, C), xs)
    print('affine error', np.max(np.abs(Anom - Adirect)) / np.max(np.abs(Adirect)))
    ev = np.linalg.eigvals(Anom)
    ev = ev[np.argsort(-ev.real)]
    print('n states', lay['nx'])
    print('max real eig at J0', ev[0].real)
    for e in ev[:12]:
        print(f'  {e.real:12.4f} {e.imag:+12.4f}j   f={abs(e.imag)/2/np.pi:8.3f} Hz')
    # scan over J box (both inverters same J)
    print('scan J (equal for both):')
    for J in [1, 1.5, 2, 3, 4, 6, 8, 10]:
        A = A0 + sum((1.0 / J) * Aq[i] for i in range(len(Aq)))
        e = np.linalg.eigvals(A)
        k = np.argmax(e.real)
        print(f'  J={J:5.1f}  max Re={e.real.max():9.4f}  at f={abs(e[k].imag)/2/np.pi:7.3f} Hz')
    # decomposition: compose subsystem linearisations through M
    nx = lay['nx']
    Ad = np.zeros((nx, nx)); Bd = np.zeros((nx, lay['nu']))
    Cd = np.zeros((lay['ny'], nx)); Dd = np.zeros((lay['ny'], lay['nu']))
    y, u = outputs_and_inputs(lay, xs, C)
    for s in subs:
        c = C[s['idx']] if s['kind'] == 'inv' else None
        xs_s, us_s = xs[s['ix']], u[s['iu']]
        fx = lambda xx: sub_rhs(s, xx, us_s, c)[0]
        fu = lambda uu: sub_rhs(s, xs_s, uu, c)[0]
        gx = lambda xx: sub_rhs(s, xx, us_s, c)[1]
        gu = lambda uu: sub_rhs(s, xs_s, uu, c)[1]
        if s['nx']:
            Ad[np.ix_(s['ix'], s['ix'])] = numjac(fx, xs_s)
            Bd[np.ix_(s['ix'], s['iu'])] = numjac(fu, us_s)
            Cd[np.ix_(s['iy'], s['ix'])] = numjac(gx, xs_s)
        Dd[np.ix_(s['iy'], s['iu'])] = numjac(gu, us_s)
    M = lay['M']
    Acomp = Ad + Bd @ M @ np.linalg.solve(np.eye(lay['ny']) - Dd @ M, Cd)
    print('decomposition error', np.max(np.abs(Acomp - Adirect)) / np.max(np.abs(Adirect)))
    y, u = outputs_and_inputs(lay, xs, C)
    invP, invQ, invV, invD = [], [], [], []
    for s in subs:
        if s['kind'] == 'inv':
            o = 0 if s['isRef'] else 1
            d = 0.0 if s['isRef'] else xs[s['ix'][0]]
            vc = xs[s['ix'][o + 9:o + 11]]
            io = rot(d).T @ u[s['iu'][0:2]]
            invP.append(float(vc @ io)); invQ.append(float(vc[1] * io[0] - vc[0] * io[1]))
            invV.append(float(np.linalg.norm(vc))); invD.append(float(d))
    out = dict(x=xs.tolist(), omegaStar=float(w), invP=invP, invQ=invQ, invV=invV, invDelta=invD,
               eigRe=[float(e.real) for e in ev], eigIm=[float(e.imag) for e in ev])
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w') as fh:
            json.dump(out, fh)


main()
