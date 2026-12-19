"""Stationary-frame (alpha-beta) simulation of the microgrid, with the controller
working through Park transforms like the Simulink EMT model. Starts with the
controller at the equilibrium and the circuit at zero, as the EMT model does."""
import numpy as np
from scipy.integrate import solve_ivp
src = open("ref_model.py").read().replace("\nmain()\n", "\n"); ns = {}; exec(compile(src, "rm", "exec"), ns)
WB = ns['WB']; vsm_control = ns['vsm_control']
P = ns['params_2inv'](); lay = ns['layout'](P)
C = [(1/p['J0'], p['D']) for p in P['inv']]
xeq, res, *_ = ns['solve_eq'](lay, C)
subs = lay['subs']; invs = [s for s in subs if s['kind']=='inv']
line_s = [s for s in subs if s['kind']=='line']; sh = [s for s in subs if s['kind']=='zshunt'][0]
def ej(th): return np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
# state: per inverter [theta, 7 ctrl, z(2) Pade, if(2), vc(2)] = 14 ; lines 2 each ; load iL 2
ni = 14
def unpack(x):
    out = []
    for k in range(2): out.append(x[k*ni:(k+1)*ni])
    o = 2*ni
    il = [x[o:o+2], x[o+2:o+4]]; iL = x[o+4:o+6]
    return out, il, iL
def rhs(t, x):
    inv, il, iL = unpack(x)
    # bus voltages: inverter buses = vc (alpha-beta); bus3 from shunt
    iinj = il[0] + il[1]            # both lines go to bus 3
    vb3 = sh['R'] * (iinj - iL)
    dx = np.zeros_like(x)
    vbus = {}
    for k, s in enumerate(invs):
        vbus[s['bus']] = inv[k][12:14]
    for k, s in enumerate(invs):
        th = inv[k][0]; xs = inv[k][1:8]; z = inv[k][8:10]; iff_ab = inv[k][10:12]; vc_ab = inv[k][12:14]
        io_ab = il[k]                # line k leaves inverter k's bus
        R = ej(th)
        vc = R.T @ vc_ab; iff = R.T @ iff_ab; io = R.T @ io_ab
        dxs, vmref = vsm_control(xs, vc, iff, io, C[k][0], C[k][1], s['pv'])
        dz = (2/s['Td'])*(vmref - z); vm = R @ (2*z - vmref)
        dif = (WB/s['Lf'])*(vm - vc_ab - s['Rf']*iff_ab)
        dvc = (WB/s['Cf'])*(iff_ab - io_ab)
        dx[k*ni:(k+1)*ni] = np.concatenate([[WB*xs[0]], dxs, dz, dif, dvc])
    o = 2*ni
    for k, ln in enumerate(line_s):
        vf = vbus[ln['frm']]; vt = vb3
        dx[o+2*k:o+2*k+2] = (WB/ln['L'])*(vf - vt - ln['R']*il[k])
    dx[o+4:o+6] = (WB/sh['L'])*(vb3 - sh['Rs']*iL)
    return dx
# initial state: controller from equilibrium, theta_i = delta_i, circuit at zero, Pade at eq
x0 = np.zeros(2*ni + 6)
for k, s in enumerate(invs):
    o = 0 if s['isRef'] else 1
    xi = xeq[s['ix']]
    x0[k*ni] = 0.0 if s['isRef'] else xi[0]
    x0[k*ni+1:k*ni+8] = xi[o:o+7]
    x0[k*ni+8:k*ni+10] = xi[o+11:o+13]     # Pade states at equilibrium
sol = solve_ivp(rhs, (0, 6), x0, method='BDF', rtol=1e-7, atol=1e-9, max_step=2e-3)
print('integration ok:', sol.success, 'steps', sol.t.size)
x = sol.y[:, -1]
inv, il, iL = unpack(x)
for k, s in enumerate(invs):
    th = inv[k][0]; R = ej(th)
    vc = R.T @ inv[k][12:14]; io = R.T @ il[k]
    Pk = vc @ io; Qk = vc[1]*io[0] - vc[0]*io[1]
    print(f"inv{k+1}: f={50*inv[k][1]:.5f} Hz  P={Pk:.5f} Q={Qk:.5f} |V|={np.linalg.norm(vc):.5f}")
d = (inv[1][0] - inv[0][0] + np.pi) % (2*np.pi) - np.pi
print('delta2 =', round(d, 5))
import json; r = json.load(open('ref.json'))
print('model:  f=%.5f P=%s Q=%s V=%s delta2=%.5f' % (50*r['omegaStar'], np.round(r['invP'],5), np.round(r['invQ'],5), np.round(r['invV'],5), r['invDelta'][1]))
