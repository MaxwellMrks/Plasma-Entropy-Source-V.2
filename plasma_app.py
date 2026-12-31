"""
Plasma striation simulator
==========================
Self-consistent kinetic model of a low-current argon or neon DC discharge, after
V. I. Kolobov, J. A. Guzman, R. R. Arslanbekov, arXiv:2111.10941.

  Eq. (8)      electrons: Fokker-Planck equation for f0(x,u,t), tensor (surface) diffusion
  Eqs. (6),(10),(11)  excitation, ionization, loss to the tube wall
  Eq. (12)     ions: drift, diffusion, ionization, radial ambipolar loss
  Poisson      electric field
  Eqs. (13)-(17)      boundary conditions

Install:   pip install numpy scipy matplotlib
App:       python plasma_app.py                 (opens in your browser; Ctrl+C quits)
No GUI:    python plasma_app.py --run 4 --gas neon --time 100 --out neon4      (saves neon4.png, neon4.npz)
Tests:     python plasma_app.py --test

Units: cm, s, V, eV, cm^-3, Torr. Cathode at x = 0 (potential -U), anode at x = L (grounded).
Plotted field: accelerating field d(phi)/dx, positive when it pushes electrons to the anode.

Choices the paper leaves open, or where this code departs from it
  * Argon cross sections: analytic fits in Phelps' form (the paper gives none).
  * Argon ion mobility 1000/p cm^2/V/s, falling at high E/p; gas 300 K; emitted electrons 1 eV.
  * Neon is an extension: the paper only simulates argon. Neon cross sections are S. F. Biagi's
    (Magboltz), taken from the PyBoltz source and thinned for linear interpolation; all 45 excited
    levels are added together and treated as one 16.62 eV loss. Ne+ mobility: S. A. Khrapak,
    arXiv:1909.04619 (modified Frost formula). Drift velocity is tested against A. G. Robertson,
    J. Phys. B 5, 648 (1972), 293 K, as tabulated by Boyle et al. (JCU ResearchOnline 34578).
  * Wall potential Phi_w: set locally so electron and ion wall losses are equal.
  * Top of energy grid: electrons are kept in the last bin. The paper's f(u_max)=0 deletes
    those that the cathode sheath accelerates past u_max; open_top=True restores it.
  * Signs follow Eq. (1), and Eqs. (15),(16) use the kinetic flux v f0/2.
  * Speed: above 2,000 uA the app solves at 2,000 uA (Fast) or 500 uA (Fastest) and scales up. In 93 mA neon tests
    at 130 V, mean current, density and field were within 20% (Fast) or 80% (Fastest) of the full calculation.
  * Only the paper's 2-level chemistry. Its "full chemistry" (metastables, stepwise and
    Penning ionization) is not given as equations, so p-type striations are NOT modelled.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")   # the solver does its own threading
import argparse, io, json, re, sys, threading, time, webbrowser
from concurrent.futures import ThreadPoolExecutor
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlsplit
import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure
import numpy as np
from scipy.linalg import solve_banded
from scipy.signal import find_peaks

# ---------------------------------------------------------------- constants
QE, EPS0 = 1.602176634e-19, 8.8541878128e-14      # C, F/cm
V1 = 5.930969e7                                   # electron speed at 1 eV, cm/s
BESSEL = 0.4318                                   # mean/peak of J0(2.405 r/R)

# ---------------------------------------------------------------- gases
# cross sections in cm^2, electron energy u in eV
def argon_m(u):                                   # argon: analytic fits in the form used by A. V. Phelps
    u = np.maximum(u, 1e-6)
    a = 6 / (1 + u/0.1 + (u/0.6)**2)**3.3
    b = 1.1*u**1.4/(1 + (u/15)**1.2)/np.sqrt(1 + (u/5.5)**2.5 + (u/60)**4.1)
    return 1e-16*(np.abs(a - b) + 0.05/(1 + u/10)**2 + 0.01*u**3/(1 + (u/12)**6))

def argon_exc(u):
    d = np.maximum(u - 11.55, 0)
    return 1e-16*(0.034*d**1.1*(1 + (u/15)**2.8)/(1 + (u/23)**5.5) + 0.023*d/(1 + u/80)**1.9)

def argon_ion(u):
    d = np.maximum(u - 15.8, 0)
    return 1e-16*(970*d/(70 + u)**2 + 0.06*d**2*np.exp(-u/9))

def argon_mob(E, p, T):                           # cm^2/V/s; 1e3 E/p -> 8250 sqrt(E/p)
    return 1000/p/np.sqrt(1 + 0.0147*np.abs(E)/p)

# neon: Biagi's tables, energies in eV and cross sections in 1e-16 cm^2
NE_MU = [0, 0.001, 0.0018217, 0.0048377, 0.010281, 0.019304, 0.033559, 0.055522, 0.088144, 0.13063, 0.18939, 0.2686,
      0.37264, 0.50573, 0.67511, 0.87918, 1.1998, 2.0014, 3.0008, 10.998, 13.608, 20, 29.995, 40, 50.008, 60]
NE_MQ = [0.161, 0.20552, 0.22214, 0.26415, 0.31652, 0.38119, 0.4604, 0.55685, 0.67078, 0.78972, 0.92131, 1.0608,
      1.2018, 1.3372, 1.4625, 1.5695, 1.6899, 1.8201, 1.9101, 2.5098, 2.6603, 2.84, 2.84, 2.78, 2.5798, 2.3]
NE_XU = [16.62, 16.625, 16.631, 16.668, 16.679, 16.706, 16.75, 16.829, 16.848, 16.862, 16.9, 16.911, 16.938, 17.02,
      17.102, 17.201, 17.401, 17.796, 18.399, 18.513, 18.525, 18.531, 18.572, 18.608, 18.62, 18.638, 18.67, 18.704,
      18.74, 18.849, 18.92, 18.952, 18.982, 19.001, 19.05, 22, 26.995, 30.002, 36.406, 60]
NE_XQ = [0, 0.0011588, 0.0014523, 0.0027136, 0.0040297, 0.0064349, 0.011634, 0.017978, 0.020285, 0.025504, 0.04685,
      0.049953, 0.050656, 0.038794, 0.033393, 0.030723, 0.029914, 0.034196, 0.046448, 0.045688, 0.049352, 0.047974,
      0.064067, 0.053431, 0.060018, 0.056445, 0.076788, 0.058434, 0.052609, 0.049582, 0.051828, 0.060233, 0.059467,
      0.054904, 0.055229, 0.10463, 0.16609, 0.18929, 0.20744, 0.20205]
NE_IU = [21.565, 22.005, 23.501, 25.996, 34.002, 39.999, 50.004, 60]
NE_IQ = [0, 0.003158, 0.019213, 0.047351, 0.14702, 0.21699, 0.32204, 0.414]

def neon_mob(E, p, T):                            # Khrapak's modified Frost formula, E/N in Td
    x = np.abs(E)/(9.6565e18*p/T)*1e17
    return 4.20*760/p*T/273.15*(1 + (0.0120*x)**1.181)**(-1/(2*1.181))

class Gas:
    def __init__(s, name, eps1, epsi, mass, sm, sx, si, mob):
        s.name, s.eps1, s.epsi, s.mass, s.sm, s.sx, s.si, s.mob = name, eps1, epsi, mass, sm, sx, si, mob
        s.mratio = 2*5.48579909e-4/mass           # 2 m/M

GASES = {"argon": Gas("Argon", 11.55, 15.8, 39.948, argon_m, argon_exc, argon_ion, argon_mob),
         "neon": Gas("Neon", 16.62, 21.565, 20.1797, lambda u: np.interp(u, NE_MU, NE_MQ)*1e-16,
                     lambda u: np.interp(u, NE_XU, NE_XQ, left=0)*1e-16, lambda u: np.interp(u, NE_IU, NE_IQ, left=0)*1e-16, neon_mob)}


class Kinetic:
    """Electron kinetic equation, Eq. (8), on a uniform (x,u) grid.

    Unknown f[i,k]; density n_i = sum_k m_k f[i,k], m_k = integral of sqrt(u) over bin k.
    The operator (d/dx - E d/du) is evaluated at cell faces as
        [f(x_{i+1}, u + s/2) - f(x_i, u - s/2)] / dx ,   s = phi_{i+1} - phi_i ,
    a difference between two points of EQUAL TOTAL ENERGY: the paper's surface
    diffusion. The divergence is the exact transpose, so particles are conserved.
    """
    def __init__(s, L, nx, p, umax=None, nper=24, ionize=True, excite=True, elastic=True, Tgas=300., open_top=False, fine=None,
                 gas="argon"):
        s.gas = G = GASES[gas]; umax = umax or 35/11.55*G.eps1      # paper: 2-3 excitation energies
        s.open_top = open_top
        s.L, s.nx, s.p = L, nx, p
        # cell widths: uniform, or refined to `fine` cm at both electrodes
        h = np.full(nx, L/nx)
        if fine and fine < L/nx:
            i = np.arange(nx); g = 1.25
            ramp = np.minimum(fine*g**np.minimum(i, 200.), 2*fine*g**np.minimum(nx - 1 - i, 200.))
            lo, hi = 0., L
            for _ in range(60):                   # bulk width that makes the cells add up to L
                mid = (lo + hi)/2; lo, hi = (mid, hi) if np.minimum(ramp, mid).sum() < L else (lo, mid)
            h = np.minimum(ramp, hi); h *= L/h.sum()
        s.h = h; s.x = np.cumsum(h) - h/2; s.d = np.diff(s.x)
        s.du = G.eps1/nper                         # excitation is an exact shift of nper bins
        s.nu = nu = int(round(umax/s.du)); s.u = u = (np.arange(nu) + .5)*s.du
        edge = np.arange(nu + 1)*s.du
        s.m = (edge[1:]**1.5 - edge[:-1]**1.5)*2/3
        s.N = N = 9.6565e18*p/Tgas                # gas density, cm^-3 (p in Torr)
        s.v = v = V1*np.sqrt(u)
        s.D = v/(3*N*G.sm(u))                  # D_r = v^2/(3 nu)
        s.w = s.m*s.D
        s.nue = N*G.sx(u)*v*excite; s.nui = N*G.si(u)*v*ionize
        # collision operator, identical in every x cell: d(m f)/dt = Cu f
        C = np.zeros((nu, nu)); r = np.arange(nu)
        C[r, r] -= s.m*(s.nue + s.nui)
        for k in range(nu):
            if s.nue[k] > 0:                      # Eq. (6)
                C[max(k - nper, 0), k] += s.m[k]*s.nue[k]
            if s.nui[k] > 0:                      # Eq. (10): two electrons, equal energies
                q = max((u[k] - G.epsi)/2/s.du - .5, 0); j = int(q); a = q - j
                C[j, k] += 2*(1 - a)*s.m[k]*s.nui[k]; C[j + 1, k] += 2*a*s.m[k]*s.nui[k]
        if elastic:                               # Gamma_u: elastic loss to gas atoms
            ue = edge[1:-1]; Tg = Tgas/11604.5
            c = G.mratio*N*G.sm(ue)*V1*ue**2     # (2m/M) nu u^{3/2}
            lo, up = r[:-1], r[1:]
            z = s.du/Tg; b = 1/np.expm1(min(z, 500.))     # exponential scheme: exact Maxwellian at rest
            for j, coef in ((up, c*(1 + b)), (lo, -c*b)):
                C[lo, j] += coef; C[up, j] -= coef
        s.C = C
        s.ci, s.cj = np.nonzero(C); s.cv = C[s.ci, s.cj]

    def maxwell(s, T):
        g = np.exp(-s.u/T); return g/(s.m*g).sum()

    def _pts(s, ushift):
        """interpolation of f at energy u: bins, weights, validity"""
        q = ushift/s.du - .5; ok = ushift > 0
        q = np.maximum(q, 0); j = np.floor(q).astype(int); a = q - j
        if s.open_top:                            # paper: f(u_max) = 0
            w0 = np.where(j < s.nu, 1 - a, 0.); w1 = np.where(j + 1 < s.nu, a, 0.)
        else:                                     # electrons above u_max stay in the top bin
            w0, w1 = 1 - a, a
        return np.minimum(j, s.nu - 1), np.minimum(j + 1, s.nu - 1), w0, w1, ok

    def geometry(s, phi):
        h = np.diff(phi)[:, None]/2
        A = s._pts(s.u[None] - h); B = s._pts(s.u[None] + h)
        return A, B, A[4] & B[4]

    def flux(s, f, phi):
        """electron flux and its response M = -int sqrt(u) D df/du du at inner faces"""
        A, B, ok = s.geometry(phi)
        i = np.arange(s.nx - 1)[:, None]
        g = (B[2]*f[i+1, B[0]] + B[3]*f[i+1, B[1]] - A[2]*f[i, A[0]] - A[3]*f[i, A[1]])/s.d[:, None]
        G = -(s.w*g*ok).sum(1)
        fm = .5*(f[1:] + f[:-1])
        M = -(s.w*np.gradient(fm, s.du, axis=1)*ok).sum(1)
        return G, np.maximum(M, 0)

    def step(s, f, phi, dt, phiL, phiR, S_cath, nuw=None, T_em=1.0):
        """one implicit step. S_cath: injected flux (cm^-2 s^-1). dt=inf gives steady state."""
        nx, nu = s.nx, s.nu; N = nx*nu
        A, B, ok = s.geometry(phi)
        i = np.arange(nx - 1)[:, None]*nu
        idx = [i + A[0], i + A[1], i + nu + B[0], i + nu + B[1]]
        val = [-A[2], -A[3], B[2], B[3]]
        W = s.w/s.d[:, None]*ok; H1 = s.h[:, None]
        R, Cc, V = [], [], []
        for a in range(4):
            for b in range(4):
                R.append(idx[a].ravel()); Cc.append(idx[b].ravel()); V.append((W*val[a]*val[b]).ravel())
        off = np.arange(nx)[:, None]*nu
        R.append((off + s.ci).ravel()); Cc.append((off + s.cj).ravel()); V.append((-s.cv*H1).ravel())
        d = s.m/dt*H1
        if nuw is not None: d = d + s.m*nuw*H1
        d = d + 1e-12*s.m
        R.append(np.arange(N)); Cc.append(np.arange(N)); V.append(d.ravel())
        rhs = f*s.m/dt*H1
        # electrodes, Eqs. (15),(16): leaving flux = v f/2, in series with the half cell
        half = s.v/2
        for side, cell, dphi in ((0, 0, phi[0] - phiL), (1, nx - 1, phi[-1] - phiR)):
            j0, j1, w0, w1, okk = s._pts(s.u + dphi)       # wall energy u -> cell energy u + dphi
            h2 = 2*s.D/s.h[cell]; tr = h2/(h2 + half); q = s.m*tr*half*okk; o = cell*nu
            for ja, wa in ((j0, w0), (j1, w1)):
                for jb, wb in ((j0, w0), (j1, w1)):
                    R.append(o + ja); Cc.append(o + jb); V.append(q*wa*wb)
            if side == 0 and S_cath:
                g = s.m*s.v*np.exp(-s.u/T_em)*okk; g = g/g.sum()*S_cath*tr
                np.add.at(rhs, (0, j0), g*w0); np.add.at(rhs, (0, j1), g*w1)
        R = np.concatenate(R); Cc = np.concatenate(Cc); V = np.concatenate(V)
        keep = V != 0; R, Cc, V = R[keep], Cc[keep], V[keep]
        ku = int((Cc - R).max()); kl = int((R - Cc).max()); H = kl + ku + 1
        ab = np.bincount((ku + R - Cc)*N + Cc, weights=V, minlength=H*N).reshape(H, N)
        return solve_banded((kl, ku), ab, rhs.ravel(), overwrite_ab=True, check_finite=False).reshape(nx, nu)

    def density(s, f): return f@s.m
    def mean_energy(s, f): return f@(s.m*s.u)/np.maximum(f@s.m, 1e-300)

NS = 1e9                                          # density unit inside the solver


def _sweep(M, rhs, cells, near, far, X):
    """eliminate cells one after another; X[i] = inverse block times (coupling to the next cell, right side)"""
    nb = M.shape[2]; prev = None
    for i in cells:
        D, b = M[i, 1].T, rhs[i]
        if prev is not None:
            L = M[i, near].T; D = D - L@prev[:, :nb]; b = b - L@prev[:, nb]
        X[i] = prev = np.linalg.solve(D, np.column_stack((M[i, far].T, b)))

def _back(X, y, cells, step, nb):
    for i in cells: y[i] = X[i][:, nb] - X[i][:, :nb]@y[i + step]

_pool = ThreadPoolExecutor(2)

def block_solve(M, rhs):
    """Block-tridiagonal elimination, one block per cell, from both ends of the tube at once on two
    cores. M[i] holds the blocks that couple cell i to cells i-1, i, i+1, each stored by columns."""
    nx, _, nb, _ = M.shape; X = [None]*nx; y = np.empty((nx, nb), M.dtype); c = nx//2
    jobs = [_pool.submit(_sweep, M, rhs, range(c), 0, 2, X), _pool.submit(_sweep, M, rhs, range(nx - 1, c, -1), 2, 0, X)]
    for j in jobs: j.result()
    L, U = M[c, 0].T, M[c, 2].T; Xl, Xr = X[c-1], X[c+1]
    y[c] = np.linalg.solve(M[c, 1].T - L@Xl[:, :nb] - U@Xr[:, :nb], rhs[c] - L@Xl[:, nb] - U@Xr[:, nb])
    jobs = [_pool.submit(_back, X, y, range(c - 1, -1, -1), 1, nb), _pool.submit(_back, X, y, range(c + 1, nx), -1, nb)]
    for j in jobs: j.result()
    return y.ravel()


class Discharge:
    """Self-consistent model: Eq. (8) electrons + Eq. (12) ions + Poisson.
    Cathode at x=0 (potential -U), grounded anode at x=L. One-dimensional along the axis."""
    def __init__(s, L=10., U=130., I_em=500e-6, p=0.4, R=1.0, nx=140, nper=20, umax=None,
                 n0=1e8, T0=3.0, T_em=1.0, dt=1e-7, Tgas=300., open_top=False, fine=0.01, nit=1, dv=2.,
                 gas="argon", eps_scale=1.):
        s.eps0 = EPS0*eps_scale                   # above 1: fast mode, see make()
        s.nit = nit; s.dtmax = dt; s.dt = 1e-10; s.dv = dv; s.rejected = s.nstep = 0
        s.k = k = Kinetic(L, nx, p, umax, nper, Tgas=Tgas, open_top=open_top, fine=fine, gas=gas); s.gas = k.gas
        s.U, s.R, s.p, s.T_em, s.Tgas = U, R, p, T_em, Tgas
        s.area = np.pi*R**2*BESSEL                # peak density -> tube current
        s.Gem = I_em/QE/s.area
        s.f = np.tile(n0*k.maxwell(T0), (nx, 1)); s.ni = np.full(nx, float(n0)); s.t = 0.
        s.phi = s.poisson(s.ni - k.density(s.f))
        s.hist = []; s.xt = []; s.pt = []; s.clipped = 0.

    def mobility(s, E): return s.gas.mob(E, s.p, s.Tgas)

    def poisson(s, rho):
        """vacuum-boundary Poisson solve for the initial state; rho = n_i - n_e (cm^-3)"""
        k = s.k; nx = k.nx; c = np.concatenate([[2/k.h[0]], 1/k.d, [2/k.h[-1]]])
        ab = np.zeros((3, nx)); ab[1] = c[:-1] + c[1:]; ab[0, 1:] = ab[2, :-1] = -c[1:-1]
        b = QE/s.eps0*rho*k.h; b[0] -= c[0]*s.U
        return solve_banded((1, 1), ab, b)

    def wall(s, f, ni):
        """Eq. (11), nu = v/(3R) above Phi_w. Phi_w is chosen locally so that electrons
        and ions reach the wall at the same rate n_i/tau (floating wall)."""
        k = s.k; g = np.maximum(f, 0)*k.m*k.v/(3*s.R)
        up = np.cumsum(g[:, ::-1], 1)[:, ::-1]    # loss from bins >= j
        need = (ni/s.tau)[:, None]
        nxt = np.hstack([up[:, 1:], np.zeros((k.nx, 1))])
        frac = np.clip((need - nxt)/np.maximum(g, 1e-30), 0, 1)
        s.Phiw = k.du*(k.nu - frac.sum(1))
        return frac*k.v/(3*s.R)

    def _advance(s):
        """One implicit time step. All f[i,k], phi_i and n_i are solved together in one banded
        linear system (Newton linearization in phi), repeated nit times."""
        k, dt, h, d, nx, nu = s.k, s.dt, s.k.h, s.k.d, s.k.nx, s.k.nu
        Ti = s.Tgas/11604.5; vth = np.sqrt(8*QE*Ti/(np.pi*s.gas.mass*1.66053907e-27))*100
        f0, n0i = s.f/NS, s.ni/NS; f, phi, ni = f0, s.phi, n0i
        K = nu//2; nb = nu + 2; NN = nx*nb                  # block: f_0..f_{K-1}, phi, n_i, f_K..
        pos = np.arange(nu) + 2*(np.arange(nu) >= K); r = np.arange(nx)
        P, I = r*nb + K, r*nb + K + 1; l, u = r[:-1], r[1:]
        half = k.v/2; du = k.du; H1 = h[:, None]; own = np.arange(nu)
        for it in range(s.nit):
            Te = 2/3*np.clip(k.mean_energy(f), .1, 30)
            s.tau = (s.R/2.4)**2/(s.mobility(0.)*(Ti + Te))       # D_a = mu_i (T_i + T_e)
            nuw = s.wall(f, ni)
            R, C, V = [], [], []; rhs = np.zeros(NN)
            def put(i, j, v):
                i, j, v = np.broadcast_arrays(i, j, v); R.append(i.ravel()); C.append(j.ravel()); V.append(v.ravel())
            def rad(i, v): rhs[:] += np.bincount(np.ravel(i), weights=np.ravel(v), minlength=NN)
            F = r[:, None]*nb + pos[None]                   # position of f[i,k]
            put(F, F, k.m*(1/dt + nuw + 1e-12)*H1); rad(F, f0*k.m/dt*H1)
            # inner faces: surface diffusion and its derivative with respect to s = phi_u - phi_l
            A, B, ok = k.geometry(phi); W = k.w/d[:, None]*ok; ll, uu = l[:, None], u[:, None]
            bins = [(ll, np.where(ok, A[0], own)), (ll, np.where(ok, A[1], own)), (uu, np.where(ok, B[0], own)), (uu, np.where(ok, B[1], own))]
            val = [-A[2], -A[3], B[2], B[3]]
            sh = np.diff(phi)[:, None]/2
            ga = (k.u - sh > du/2)/(2*du); gb = (k.u + sh > du/2)/(2*du)
            der = [-ga, ga, -gb, gb]
            fv = [f[c, j] for c, j in bins]; ix = [c*nb + pos[j] for c, j in bins]
            g0 = sum(v*x for v, x in zip(val, fv)); gs = sum(v*x for v, x in zip(der, fv)); s0 = 2*sh
            for a in range(4):
                for b in range(4): put(ix[a], ix[b], W*val[a]*val[b])
                q = W*(val[a]*gs + der[a]*g0)
                put(ix[a], P[u][:, None], q); put(ix[a], P[l][:, None], -q); rad(ix[a], q*s0)
            # electrodes, Eqs. (15),(16): leaving flux v f/2 in series with half a cell; injection
            for c, pw in ((0, -s.U), (nx - 1, 0.)):
                dp = phi[c] - pw; j0, j1, w0, w1, okk = k._pts(k.u + dp)
                gg = (k.u + dp > du/2)/du*okk; h2 = 2*k.D/h[c]; tr = h2/(h2 + half); q = k.m*tr*half*okk
                js, ws, ds = (j0, j1), (w0, w1), (-gg, gg)
                fw = w0*f[c, j0] + w1*f[c, j1]; fd = gg*(f[c, j1] - f[c, j0])
                inj = np.zeros(nu)
                if c == 0:
                    inj = k.m*k.v*np.exp(-k.u/s.T_em)*okk; inj = inj/max(inj.sum(), 1e-300)*s.Gem/NS*tr
                for a in range(2):
                    for b in range(2): put(c*nb + pos[js[a]], c*nb + pos[js[b]], q*ws[a]*ws[b])
                    e = q*(ws[a]*fd + ds[a]*fw) - inj*ds[a]
                    put(c*nb + pos[js[a]], P[c], e); rad(c*nb + pos[js[a]], e*phi[c] + inj*ws[a])
            # ions, Eq. (12)
            cm, cp, muf, bi = s.ion_coef(phi, Ti, vth)
            Mi = muf[1:-1]*.5*(ni[1:] + ni[:-1])/d; ds0 = np.diff(phi)
            put(I, I, (1/dt + 1/s.tau)*h); rad(I, n0i/dt*h);
            for sg, c in ((1, l), (-1, u)):
                put(I[c], I[l], sg*cm); put(I[c], I[u], -sg*cp)
                put(I[c], P[u], -sg*Mi); put(I[c], P[l], sg*Mi); rad(I[c], -sg*Mi*ds0)
            put(I[[0, -1]], I[[0, -1]], np.array(bi))
            # Poisson
            qp = NS*QE/s.eps0*h; c = np.concatenate([[2/h[0]], 1/d, [2/h[-1]]])
            put(P, P, c[:-1] + c[1:]); put(P[l], P[u], -c[1:-1]); put(P[u], P[l], -c[1:-1])
            put(P, I, -qp); rhs[P[0]] -= c[0]*s.U
            R, C, V = np.concatenate(R), np.concatenate(C), np.concatenate(V)
            cr, cc = R//nb, C//nb                           # cell of the row and of the column
            M = np.bincount(((3*cr + cc - cr + 1)*nb + C - cc*nb)*nb + R - cr*nb, weights=V, minlength=3*nx*nb*nb).reshape(nx, 3, nb, nb)
            # collisions inside a cell, source of ions, charge density: same pattern in every cell
            for i, j, v, w in ((pos[k.ci], pos[k.cj], -k.cv, h), (np.full(nu, K + 1), pos, -k.m*k.nui, h), (np.full(nu, K), pos, k.m, qp)):
                M[:, 1, j, i] += w[:, None]*v
            x = block_solve(M, rhs.reshape(nx, nb))
            fn = x[F]; phi = x[P]; ni = np.maximum(x[I], 1e-6)
            ps = np.maximum(fn, 0); n1 = np.maximum(fn@k.m, 1e-9); n2 = np.maximum(ps@k.m, 1e-30)
            s.clipped = 1 - n1.sum()/n2.sum(); f = ps*(n1/n2)[:, None]   # positivity limiter
        return f*NS, phi, ni*NS

    def step(s):
        """adaptive step: retry with a smaller dt if the field moved too far for the linearization"""
        while True:
            f, phi, ni = s._advance()
            ch = np.abs(np.diff(phi - s.phi, prepend=0, append=0)).max()
            good = np.isfinite(ch) and ch < 3*s.dv and s.clipped < 0.02
            if good or s.dt < 1e-13: break
            s.dt *= 0.3; s.rejected += 1
        s.f, s.phi, s.ni = f, phi, ni; s.S = f@(s.k.m*s.k.nui); s.t += s.dt; s.nstep += 1
        s.dt = min(s.dt*min(1.3, max(.5, .9*s.dv/max(ch, 1e-9))), s.dtmax)
        return s

    def ion_coef(s, phi, Ti, vth):
        """Scharfetter-Gummel ion flux, Eq. (12), and electrode loss, Eq. (17)"""
        k = s.k; ph = np.concatenate([[-s.U], phi, [0.]]); h = np.concatenate([[k.h[0]/2], k.d, [k.h[-1]/2]])
        s.E = E = -np.diff(ph)/h; mu = s.mobility(E); z = np.clip(E[1:-1]*k.d/Ti, -500, 500)
        B = lambda y: np.where(np.abs(y) < 1e-6, 1 - y/2, y/np.expm1(np.where(np.abs(y) < 1e-6, 1, y)))
        c = mu[1:-1]*Ti/k.d
        return c*B(-z), c*B(z), mu, (vth/4 + max(-E[0], 0)*mu[0], vth/4 + max(E[-1], 0)*mu[-1])

    def current(s):
        """discharge current (A): conduction current averaged over the gap (paper: Bessel radial profile)"""
        k = s.k; Ge, _ = k.flux(s.f, s.phi); E = -np.diff(s.phi)/k.d; mu = s.mobility(E)
        nf = .5*(s.ni[1:] + s.ni[:-1])
        J = mu*nf*E - mu*s.Tgas/11604.5*np.diff(s.ni)/k.d - Ge
        return -QE*s.area*(J*k.d).sum()/k.d.sum()

    def record(s):
        s.xt.append(s.k.density(s.f).astype(np.float32)); s.pt.append(s.phi.astype(np.float32)); s.hist.append((s.t, s.current(), -s.E[-1]))


# ================================================================ analysis
def analyse(d, frac=0.6):
    """Striation frequency, wavelength, speed and potential drop, Eq. (18), from the last
    part of the run: dominant temporal Fourier mode of n_e and its phase along x."""
    h = np.array(d.hist); t = h[:, 0]; k = d.k
    out = dict(gas=k.gas.name, eps1=k.gas.eps1, time_us=d.t*1e6, current_mA=None, field=None, density=None, striation="too early to tell")
    sel = t > t[-1]*(1 - frac)
    if sel.sum() < 24:                            # too short for averages: show the present values
        q = (k.x > .3*k.L) & (k.x < .9*k.L); xm, pm = k.x[q], d.pt[-1][q]
        out.update(current_mA=float(h[-1, 1]*1e3), field=float((pm[-1] - pm[0])/(xm[-1] - xm[0])), density=float(d.xt[-1][q].mean())); return out
    X = np.array(d.xt)[sel]; ts = t[sel]; w = np.gradient(ts)
    q = (k.x > .3*k.L) & (k.x < .9*k.L)
    ph = np.array(d.pt)[sel]; xm = k.x[q]
    out["current_mA"] = float((h[sel, 1]*w).sum()/w.sum()*1e3)
    Em = float(np.average([(p[q][-1] - p[q][0])/(xm[-1] - xm[0]) for p in ph], weights=w))
    mean = np.average(X, axis=0, weights=w); out["field"] = Em; out["density"] = float(mean[q].mean())
    n = len(ts); tu = np.linspace(ts[0], ts[-1], n)
    Y = np.stack([np.interp(tu, ts, X[:, i]) for i in np.flatnonzero(q)], 1)/mean[q]
    s = np.arange(n) - (n - 1)/2; Y = Y - Y.mean(0); Y -= np.outer(s, s@Y)/(s@s)
    out["modulation"] = float(Y.std(0).mean())
    Z = np.fft.rfft(Y*np.hanning(n)[:, None], 16*n, axis=0); P = (np.abs(Z)**2).sum(1)
    fr = np.fft.rfftfreq(16*n, tu[1] - tu[0]); lo = fr >= 1.5/(tu[-1] - tu[0]); P = P*lo
    j = int(P.argmax()); f = fr[j]; first = int(np.argmax(lo))
    if out["modulation"] < 0.03:
        out["striation"] = "no moving striations (density steady to %.1f%%)" % (100*out["modulation"]); return out
    fade = Y[2*n//3:].std(0).mean()/max(Y[:n//3].std(0).mean(), 1e-12)
    if j <= first:
        out["striation"] = "changing slowly; simulate longer to measure a frequency"; return out
    phase = np.unwrap(np.angle(Z[j])); amp = np.abs(Z[j])
    kx = np.polyfit(xm, phase, 1, w=amp)[0]; lam = 2*np.pi/abs(kx)
    if lam > k.L:
        out["striation"] = "oscillating, but no travelling wave resolved"; return out
    out.update(freq_kHz=float(f/1e3), wavelength=float(lam), speed=float(lam*f/100), drop=float(lam*Em),
               striation="moving toward the " + ("cathode" if kx > 0 else "anode") + (", fading out" if fade < .6 else ""))
    return out


# ================================================================ figures
BLUE, ORANGE, GREY = "#1f5fa8", "#c4560c", "#6b6b6b"

def figure(d, res=None):
    k = d.k; x = k.x; ne = k.density(d.f); fig = Figure(figsize=(12, 7.2), layout="constrained")
    fig.get_layout_engine().set(w_pad=.12, h_pad=.1); ax = fig.subplots(2, 3)
    fig.suptitle(f"{k.gas.name}, {k.p:g} Torr, {d.U:g} V, {k.L:g} cm gap, {2*d.R:g} cm tube, {d.t*1e6:.0f} µs", fontsize=11, color=GREY)
    a = ax[0, 0]; q = (x > .15*k.L)
    a.plot(x, ne/1e8, color=BLUE, label="electrons"); a.plot(x, d.ni/1e8, "--", color=ORANGE, label="ions")
    a.set(title="Charged-particle density", xlabel="Distance from cathode (cm)", ylabel=r"Density ($10^8$ cm$^{-3}$)")
    a.set_ylim(0, 1.35*max(ne[q].max(), d.ni[q].max())/1e8); a.legend(frameon=False, loc="upper right", ncols=2)
    a = ax[0, 1]; E = np.gradient(d.phi, x)
    a.plot(x, E, color=BLUE); a.axhline(0, color=GREY, lw=.6); v = E[q]; pad = .15*np.ptp(v) + 1
    a.set(title="Accelerating field", xlabel="Distance from cathode (cm)", ylabel="Field (V/cm)",
          ylim=(min(v.min(), 0) - pad, v.max() + pad))
    a = ax[0, 2]; a.plot(x, 2/3*k.mean_energy(d.f), color=BLUE)
    Te = 2/3*k.mean_energy(d.f); a.set(title="Electron temperature", xlabel="Distance from cathode (cm)", ylabel="Temperature (eV)",
                                       ylim=(0, 1.2*Te[q].max()))
    a = ax[1, 0]; F = np.log10(np.maximum(d.f/d.f.max(), 1e-6))
    m = a.pcolormesh(x, k.u, F.T, cmap="viridis", vmin=-6, vmax=0, shading="nearest", rasterized=True)
    e1 = k.gas.eps1; a.axhline(e1, color="w", ls="--", lw=.8); a.text(.98*k.L, e1 + .3, f"{e1:g} eV", color="w", ha="right", va="bottom", fontsize=9)
    a.set(title="Electron energy distribution", xlabel="Distance from cathode (cm)", ylabel="Kinetic energy (eV)", ylim=(0, 2.16*e1))
    fig.colorbar(m, ax=a, label=r"log$_{10}$ $f_0$ / max")
    a = ax[1, 1]; H = np.array(d.hist)
    if len(H) > 3:
        X = np.array(d.xt)[-1500:]/1e8; T = H[-1500:, 0]*1e6
        m = a.pcolormesh(x, T, X, cmap="viridis", vmin=0, vmax=np.percentile(X[len(X)//3:][:, q], 99.5), shading="nearest", rasterized=True)
        fig.colorbar(m, ax=a, label=r"Electron density ($10^8$ cm$^{-3}$)")
    a.set(title="Density in space and time", xlabel="Distance from cathode (cm)", ylabel="Time (µs)")
    a = ax[1, 2]
    if len(H) > 3:
        i = int(np.searchsorted(x, .6*k.L)); a.plot(H[:, 0]*1e6, np.array(d.xt)[:, i]/1e8, color=BLUE)
    a.set(title="Density at 60% of the gap", xlabel="Time (µs)", ylabel=r"Electron density ($10^8$ cm$^{-3}$)"); a.set_ylim(bottom=0)
    for a in (ax[0, 0], ax[0, 1], ax[0, 2], ax[1, 2]):
        a.spines[["top", "right"]].set_visible(False); a.set_xlim(0, None)
    return fig

def beam(E0=20., L=5., p=1., T_em=1., loss=False, gas="argon"):
    """Paper's Fig. 1: steady electrons in a uniform field, one excited level"""
    # neon excites far more weakly than argon, so electrons overshoot the threshold: allow higher energies
    if gas == "neon": T_em = 2*T_em
    umax = GASES[gas].eps1*(2.08 if gas == "argon" else 3.5)
    k = Kinetic(L, 400, p, umax, nper=96, ionize=False, elastic=loss, gas=gas)
    f = k.step(np.zeros((k.nx, k.nu)), k.x*E0, np.inf, 0., E0*L, 1e15, T_em=T_em)
    return k, f

def bunch_period(k, f):
    """mean distance between the minima of the mean energy; the last one is distorted by the absorbing anode"""
    e = k.mean_energy(f); i = find_peaks(-e, prominence=.1*np.ptp(e))[0][:-1]
    return float(np.diff(k.x[i]).mean()) if len(i) > 1 else float("nan")

def beam_figure(E0=20., L=5., p=1., T_em=1., gas="argon"):
    k, f = beam(E0, L, p, T_em, gas=gas); e1 = k.gas.eps1; fig = Figure(figsize=(12, 7.2), layout="constrained"); a, b = fig.subplots(2, 1, sharex=True)
    m = a.pcolormesh(k.x, k.u, np.maximum(f, 0).T, cmap="viridis", vmin=0, vmax=np.percentile(f[k.nx//20:], 99.7), shading="nearest", rasterized=True)
    a.axhline(e1, color="w", ls="--", lw=.8); fig.colorbar(m, ax=a, label="Distribution $f_0$ (arb. units)")
    per = bunch_period(k, f)
    a.set(title=f"{k.gas.name}, {p:g} Torr: electrons climb lines of constant total energy, then drop by {e1:g} eV", ylabel="Kinetic energy (eV)", ylim=(0, 1.73*e1 if gas == "argon" else 2.6*e1))
    b.plot(k.x, k.mean_energy(f), color=BLUE); b.set(title=f"Period from the simulation {per:.3f} cm; theory {e1:g} eV / E = {e1/E0:.3f} cm",
          xlabel="Distance from cathode (cm)", ylabel="Mean energy (eV)", xlim=(0, L), ylim=(0, None)); b.spines[["top", "right"]].set_visible(False)
    return fig, dict(period_simulated=per, period_theory=e1/E0)


# ================================================================ self-tests
def tests():
    ok = True
    def show(name, val, good):
        nonlocal ok; ok &= bool(good); print(("PASS  " if good else "FAIL  ") + name + ": " + val)
    for gas, E0, p in (("argon", 12., 1.), ("argon", 20., 1.), ("neon", 20., 4.), ("neon", 30., 4.)):
        k, f = beam(E0, 5. if gas == "argon" else 7., p, gas=gas); r = bunch_period(k, f); e1 = k.gas.eps1
        show(f"{gas} bunching period at {E0:g} V/cm", f"{r:.4f} cm, theory {e1/E0:.4f}", abs(r*E0/e1 - 1) < .02)
    # neon drift velocity (10^3 m/s) against E/N (Td), Robertson 1972, 293 K
    G = GASES["neon"]; u = np.r_[np.linspace(1e-6, 1, 4000), np.linspace(1.001, 40, 8000)]; q = G.sm(u)*1e-4; g = V1/100; worst = 0.
    for td, v in ((.0152, .976), (.0607, 1.723), (.2428, 3.115), (.7589, 5.17), (1.336, 6.542)):
        e = td*1e-21; w = 1/(293/11604.5 + e**2/(3*G.mratio*q**2*u))
        f = np.exp(-np.r_[0, np.cumsum(.5*(w[1:] + w[:-1])*np.diff(u))]); I = lambda y: (.5*(y[1:] + y[:-1])*np.diff(u)).sum()
        worst = max(worst, abs(g/3*e*I(u/q*f*w)/I(np.sqrt(u)*f)/1e3/v - 1))
    show("neon electron drift velocity vs measurement", f"worst difference {100*worst:.1f}%", worst < .02)
    k = Kinetic(5, 200, 1., 24., nper=48, ionize=False, elastic=False, fine=.01)
    f = k.step(np.zeros((k.nx, k.nu)), k.x*8., np.inf, 0., 40., 1e15); G, _ = k.flux(f, k.x*8.)
    show("steady flux is the same everywhere", f"spread {np.ptp(G)/G.mean():.1e}", np.ptp(G)/G.mean() < 1e-4)
    C = k.C.sum(0)/(k.m*k.nue + 1e-30); show("excitation conserves electrons", f"error {np.abs(C[k.nue > 0]).max():.1e}", np.abs(C[k.nue > 0]).max() < 1e-10)
    for gas in GASES:
        k = Kinetic(5, 20, 1., nper=20, excite=False, elastic=False, gas=gas); s = k.nui > 0
        g = k.C.sum(0)[s]/(k.m*k.nui)[s]; show(f"each {gas} ionization adds one electron", f"net {g.min():.6f} to {g.max():.6f}", np.abs(g - 1).max() < 1e-9)
    k = Kinetic(5, 20, 1., 6., nper=96, excite=False, ionize=False, Tgas=3000.); T = 3000/11604.5
    M = k.C.copy(); M[0] = k.m; b = np.zeros(k.nu); b[0] = 1; f = np.linalg.solve(M, b)
    show("elastic collisions relax to the gas temperature", f"{2/3*f@(k.m*k.u):.4f} eV, gas {T:.4f}", abs(2/3*f@(k.m*k.u)/T - 1) < .02)
    d = Discharge(L=4, U=100, I_em=1e-5, nx=70, nper=16, dt=2e-8)
    for _ in range(60): d.step()
    r = np.diff(np.concatenate([[2*(d.phi[0] + d.U)/d.k.h[0]], np.diff(d.phi)/d.k.d, [-2*d.phi[-1]/d.k.h[-1]]]))/d.k.h
    e = np.abs(r + QE/EPS0*(d.ni - d.k.density(d.f))).max()/(QE/EPS0*d.ni.max())
    show("Poisson's equation holds after 60 coupled steps", f"residual {e:.1e} of e*n", e < 1e-6)
    print("All tests passed." if ok else "SOME TESTS FAILED."); return ok


# ================================================================ presets and web interface
PRESETS = {                                     # numbers follow Table 1 of the paper (2-level cases)
    "1": dict(L=5, U=100, I=5e-5, p=1.0, R=1.0, n0=1e3), "2": dict(L=5, U=100, I=5e-2, p=1.0, R=1.0, n0=1e6),
    "3": dict(L=10, U=130, I=5, p=0.4, R=1.0, n0=1e7), "4": dict(L=10, U=130, I=500, p=0.4, R=1.0, n0=1e8),
    "6": dict(L=20, U=160, I=500, p=0.4, R=1.0, n0=1e8), "9": dict(L=10, U=130, I=125, p=0.4, R=0.5, n0=1e8)}
LIMITS = dict(L=(2, 40), U=(20, 400), I=(1e-6, 1e5), p=(.1, 3), R=(.2, 3), n0=(1e2, 1e12), nx=(60, 500), nper=(12, 48))

NAMES = dict(L="Gap (cm)", U="Voltage (V)", I="Emission current (µA)", p="Pressure (Torr)", R="Tube radius (cm)",
             n0="Starting density", nx="Cells along the tube", nper="Energy bins", time="Time to simulate (µs)")
HIGH = 5000.                                    # µA; the paper stays at or below 500

def number(key, v):
    """accepts 93000, 93,000, 9.3e4 and, for the current, 93 mA"""
    m = re.fullmatch(r"([-+.\deE,]+)\s*([a-zA-Zµμ]*)", str(v).strip()); t, unit = m.groups() if m else ("", "")
    if re.fullmatch(r"\d{1,3}(,\d{3})+(\.\d*)?", t): t = t.replace(",", "")
    scale = {"": 1, "ua": 1, "µa": 1, "μa": 1, "ma": 1e3, "a": 1e6} if key == "I" else {"": 1}
    try: return float(t)*scale[unit.lower()]
    except (ValueError, KeyError): raise ValueError(f"{NAMES[key]}: '{v}' is not a number I can read") from None

def make(q):
    v = {}
    for key, (lo, hi) in LIMITS.items():
        dflt = {"nx": 14*v["L"] if v["L"] > 10 else 140, "nper": 20} if key in ("nx", "nper") else {}
        v[key] = number(key, q.get(key) or dflt.get(key, ""))
        if not lo <= v[key] <= hi: raise ValueError(f"{NAMES[key]} must be between {lo:,g} and {hi:,g}".replace("1e+05", "100,000"))
    if str(q.get("fast", "2000")) not in ("2000", "500", "off"): raise ValueError("unknown speed setting")
    gas = q.get("gas", "argon")
    if gas not in GASES: raise ValueError("gas must be argon or neon")
    # Fast mode. With this 2-level chemistry every equation is proportional to density except Poisson's. Raising
    # eps0 by S is therefore exactly a run at 1/S of the current, scaled back up: the bulk plasma stays neutral
    # and only the very thin space-charge layers get thicker. It allows far longer time steps.
    fast = str(q.get("fast", "2000")); scale = 1. if fast == "off" else max(1., v["I"]/float(fast))
    fine = .01*min(1., (1000*scale/v["I"])**.5) # thinner cathode sheath at high current: finer cells there
    d = Discharge(gas=gas, L=v["L"], U=v["U"], I_em=v["I"]*1e-6, p=v["p"], R=v["R"], n0=v["n0"], nx=int(v["nx"]) + (30 if v["I"] > HIGH else 0),
                  nper=int(v["nper"]), fine=fine, eps_scale=scale)
    d.scale = scale; d.I_em = v["I"]; return d

def advance(d, tend, stop=lambda: False, lock=None, drec=2.5e-7):
    nxt = 0. if not d.hist else d.hist[-1][0] + drec
    while d.t < tend and not stop():
        if lock: lock.acquire()
        try:
            d.step()
            if not np.isfinite(d.f).all() or np.abs(d.phi).max() > 50*d.U:
                raise FloatingPointError("the solution became unstable; try more cells (nx) or a lower current")
            if d.t >= nxt: d.record(); nxt = d.t + drec
        finally:
            if lock: lock.release()

class Session:
    def __init__(s): s.lock, s.d, s.th, s.halt, s.err, s.tend = threading.Lock(), None, None, False, "", 0.
    def running(s): return s.th is not None and s.th.is_alive()
    def start(s, q):
        s.stop(); tend = number("time", q.get("time", 100))*1e-6
        if not 0 < tend <= 5e-3: raise ValueError("Time to simulate must be between 0 and 5,000 µs")
        if q.get("resume") and s.d is not None: tend += s.d.t
        else: s.d = make(q)
        s.tend, s.err, s.halt = tend, "", False; s.t0, s.c0 = s.d.t, time.time()
        def work():
            try: advance(s.d, tend, lambda: s.halt, s.lock, min(2.5e-7, (tend - s.t0)/200))
            except Exception as e: s.err = str(e)
        s.th = threading.Thread(target=work, daemon=True); s.th.start()
    def stop(s):
        s.halt = True
        if s.th: s.th.join()

PAGE = """<!doctype html><meta charset=utf-8><meta name=viewport content="width=device-width"><title>Plasma striation simulator</title><style>
*{box-sizing:border-box}body{margin:0;font:15px/1.45 system-ui,sans-serif;color:#1c2430;background:#fff;display:flex;flex-wrap:wrap}
form{width:270px;padding:18px;border-right:1px solid #d9dee5;min-height:100vh}main{flex:1 1 560px;padding:18px;min-width:0}
h1{font-size:19px;margin:0 0 12px}h2{font-size:15px;margin:20px 0 6px}label{display:block;margin:9px 0 2px}
input,select,button{font:inherit;width:100%;padding:6px 8px;border:1px solid #9aa5b1;border-radius:4px;background:#fff;color:inherit}
button{margin-top:9px;cursor:pointer}button.go{background:#1f5fa8;color:#fff;border-color:#1f5fa8}button:disabled{opacity:.45;cursor:default}
:focus-visible{outline:3px solid #e0a030;outline-offset:1px}img{width:100%;max-width:1300px;display:block}table{border-collapse:collapse;margin:4px 0 14px}
td{padding:2px 22px 2px 0}td+td{font-variant-numeric:tabular-nums}#msg{min-height:1.5em;margin:0 0 6px}.err{color:#a3150f}
@media(max-width:860px){form{width:100%;min-height:0;border-right:0;border-bottom:1px solid #d9dee5}}</style>
<form id=f><h1>Plasma striation simulator</h1><label for=preset>Case from the paper's Table 1</label><select id=preset></select>
<label for=gas>Gas</label><select id=gas name=gas><option value=argon>Argon<option value=neon>Neon</select>
<label for=L>Gap (cm)</label><input id=L name=L><label for=U>Voltage (V)</label><input id=U name=U><label for=I>Emission current (µA)</label><input id=I name=I>
<label for=p>Pressure (Torr)</label><input id=p name=p><label for=R>Tube radius (cm)</label><input id=R name=R><label for=n0>Starting density (cm⁻³)</label><input id=n0 name=n0>
<label for=time>Time to simulate (µs)</label><input id=time name=time value=100><label for=nx>Cells along the tube</label><input id=nx name=nx value=140>
<label for=nper>Energy bins per excitation energy</label><input id=nper name=nper value=20>
<label for=fast>Speed (high currents only)</label><select id=fast name=fast><option value=2000>Fast<option value=500>Fastest, rougher<option value=off>Full calculation, hours</select>
<button class=go id=go type=submit>Start</button><button type=button id=more>Continue run</button><button type=button id=stop>Stop</button><button type=button id=save>Save data (.npz)</button>
<h2>Uniform-field demo</h2><label for=E0>Field (V/cm)</label><input id=E0 value=20><button type=button id=beam>Show electron bunching</button></form>
<main><p id=msg role=status>Choose a case and press Start. Pick a gas under the case. In argon, case 3 settles to standing striations, case 4 gives moving ones. A 100 µs run takes a few minutes.</p><table id=t></table><img id=im alt="" hidden></main>
<script>const P=__P__,N={1:"1: Townsend, 50 pA",2:"2: subnormal, 50 nA",3:"3: standing striations",4:"4: moving striations",6:"6: long gap, 20 cm",9:"9: narrow tube"},$=i=>document.getElementById(i);
for(const k in P)$("preset").add(new Option(N[k],k));const load=()=>{const c=P[$("preset").value];for(const k in c)$(k).value=c[k]>=1e3?c[k].toExponential():c[k];$("nx").value=c.L>10?14*c.L:140};$("preset").value="4";load();$("preset").onchange=load;
let mode="",busy=false,drawn=0;const say=(m,e)=>{$("msg").textContent=m;$("msg").className=e?"err":""};
async function post(u,b){const r=await fetch(u,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(b||{})});const j=await r.json();if(j.error)throw Error(j.error);return j}
const vals=()=>Object.fromEntries(new FormData($("f")));
const go=async x=>{try{await post("/start",{...vals(),...x});mode="run";drawn=0;tick()}catch(e){say(e.message,1)}};
$("f").onsubmit=e=>{e.preventDefault();go({})};$("more").onclick=()=>go({resume:1});$("stop").onclick=()=>post("/stop").then(tick);$("save").onclick=()=>location="/data.npz";
const show=u=>new Promise(r=>{const i=new Image;i.onload=()=>{$("im").src=i.src;$("im").hidden=false;r()};i.onerror=r;i.src=u});
const rows=o=>{$("t").replaceChildren(...Object.entries(o).map(([k,v])=>{const r=document.createElement("tr");for(const s of[k,v]){const c=document.createElement("td");c.textContent=s;r.append(c)}return r}))};
$("I").onchange=()=>{const t=$("I").value.replace(/,/g,""),i=parseFloat(t)*(/ma/i.test(t)?1e3:1);if(i>2000&&+$("n0").value<2e5*i){$("n0").value=(2e5*i).toExponential(1);say("High current: starting density raised to "+$("n0").value+" so that the run starts smoothly."+(i>5000?" Keep Speed on Fast: the full calculation can take many hours.":""))}};
$("beam").onclick=async()=>{mode="beam";drawn=0;rows({});say("Solving…");try{const E=+$("E0").value;if(!(E>=5&&E<=60))throw Error("Field must be between 5 and 60 V/cm");await show("/beam.png?E="+E+"&gas="+$("gas").value);$("im").alt="Electron distribution in a uniform field";say($("gas").value=="argon"?"Electrons in a uniform field, as in the paper's Figure 1.":"Neon version of the paper's Figure 1, at 4 Torr so that the bunches stay sharp.")}catch(e){say(e.message,1)}};
async function tick(){if(busy)return;busy=true;try{const s=await(await fetch("/status")).json();$("stop").disabled=!s.running;$("more").disabled=$("save").disabled=!s.has||s.running;
if(s.has&&!mode)mode="run";if(mode=="run"&&s.has){say(s.error?"Stopped: "+s.error:(s.running?"Running: ":"Finished: ")+s.t.toFixed(s.t<10?2:1)+" of "+s.tend.toFixed(0)+" µs"+(s.left?", about "+(s.left<90?Math.round(s.left)+" s":s.left<5400?Math.round(s.left/60)+" min":(s.left/3600).toFixed(1)+" h")+" left":""),s.error);rows(s.rows);if(!s.running||Date.now()-drawn>10000){await show("/plot.png?"+Date.now());drawn=Date.now()}$("im").alt="Density, field, temperature, energy distribution and space-time plots of the discharge"}}catch(e){say("The Python program is not answering. Is it still running?",1)}busy=false}
setInterval(()=>{if(mode=="run"&&!$("stop").disabled)tick()},2500);tick()</script>"""

def table(r):
    f = lambda v, s: "–" if v is None else s % v
    out = {"Gas": r["gas"], "Discharge current": f(r["current_mA"], "%.3g mA"), "Mean field in the column": f(r["field"], "%.2f V/cm"),
           "Mean electron density": f(r["density"], "%.2e cm⁻³"), "Striations": r["striation"]}
    if "freq_kHz" in r:
        out.update({"Frequency": "%.1f kHz" % r["freq_kHz"], "Wavelength": "%.2f cm" % r["wavelength"], "Speed": "%.0f m/s" % r["speed"],
                    "Potential drop per striation": "%.1f V (%g V for s-type)" % (r["drop"], r["eps1"])})
    return out

def data_bytes(d):
    b = io.BytesIO(); H = np.array(d.hist)
    np.savez_compressed(b, gas=d.gas.name, x=d.k.x, u=d.k.u, f0=d.f, ne=d.k.density(d.f), ni=d.ni, phi=d.phi, time=H[:, 0], current=H[:, 1],
                        ne_xt=np.array(d.xt), phi_xt=np.array(d.pt)); return b.getvalue()

def serve(port=8765, browser=True):
    S = Session()
    class H(BaseHTTPRequestHandler):
        def log_message(s, *a): pass
        def out(s, body, kind="application/json", extra=()):
            if not isinstance(body, bytes): body = (body if isinstance(body, str) else json.dumps(body)).encode()
            s.send_response(200); s.send_header("Content-Type", kind); s.send_header("Content-Length", str(len(body)))
            for a in extra: s.send_header(*a)
            s.end_headers(); s.wfile.write(body)
        def local(s):                            # answer only this computer's own page
            good = s.headers.get("Host", "").split(":")[0] in ("127.0.0.1", "localhost")
            if not good: s.send_error(403)
            return good
        def png(s, fig):
            b = io.BytesIO(); fig.savefig(b, format="png", dpi=110); s.out(b.getvalue(), "image/png")
        def do_GET(s):
            if not s.local(): return
            u = s.path.split("?")[0]
            if u == "/": return s.out(PAGE.replace("__P__", json.dumps(PRESETS)), "text/html; charset=utf-8")
            if u == "/beam.png":
                q = parse_qs(urlsplit(s.path).query); gas = q.get("gas", ["argon"])[0]
                try: E = min(max(float(q["E"][0]), 5.), 60.)
                except (KeyError, ValueError): return s.send_error(400)
                if gas not in GASES: return s.send_error(400)
                n = gas == "neon"; return s.png(beam_figure(E, L=min(7. if n else 5., (140 if n else 100)/E), p=4. if n else 1., gas=gas)[0])
            if u == "/status":
                r = dict(running=S.running(), has=S.d is not None and len(S.d.hist) > 0, error=S.err)
                if r["has"]:
                    with S.lock: a = analyse(S.d)
                    done = S.d.t - S.t0; used = time.time() - S.c0
                    r["left"] = (S.tend - S.d.t)*used/done if r["running"] and used > 15 and done > 0 else None
                    r.update(t=S.d.t*1e6, tend=S.tend*1e6, rows={**table(a), **({"Method": f"fast mode, solved at {S.d.I_em/S.d.scale:,.0f} µA and scaled up {S.d.scale:.0f} times"} if S.d.scale > 1 else {}), **({"Caution": "far above the paper's range (0.5 mA emission or less); treat as a rough estimate"} if S.d.I_em > HIGH else {})})
                return s.out(r)
            if S.d is None or not S.d.hist or u not in ("/plot.png", "/data.npz"): return s.send_error(404)
            with S.lock:
                if u == "/plot.png": fig = figure(S.d)
                else: b = data_bytes(S.d)
            if u == "/plot.png": s.png(fig)
            else: s.out(b, "application/octet-stream", [("Content-Disposition", "attachment; filename=plasma_run.npz")])
        def do_POST(s):
            if not s.local(): return
            if s.headers.get("Content-Type") != "application/json": return s.send_error(415)
            try:
                q = json.loads(s.rfile.read(int(s.headers.get("Content-Length", 0))) or "{}")
                if s.path == "/start": S.start(q)
                elif s.path == "/stop": S.stop()
                s.out({"ok": True})
            except (ValueError, KeyError, TypeError) as e: s.out({"error": "Please check: " + str(e)})
    srv = ThreadingHTTPServer(("127.0.0.1", port), H); url = f"http://127.0.0.1:{srv.server_port}"
    print("Plasma striation simulator:", url, " (Ctrl+C to quit)", flush=True)
    if browser: webbrowser.open(url)
    try: srv.serve_forever()
    except KeyboardInterrupt: S.stop()

def main():
    ap = argparse.ArgumentParser(description="Kinetic model of striations in argon and neon discharges")
    ap.add_argument("--run", choices=PRESETS, help="run a Table 1 case without the interface")
    ap.add_argument("--gas", choices=GASES, default="argon")
    ap.add_argument("--time", type=float, default=100, help="microseconds to simulate"); ap.add_argument("--out", default="plasma_run")
    ap.add_argument("--test", action="store_true"); ap.add_argument("--port", type=int, default=8765); ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args()
    if a.test: sys.exit(0 if tests() else 1)
    if not a.run: return serve(a.port, not a.no_browser)
    d = make({**PRESETS[a.run], "gas": a.gas}); t0 = time.time()
    for i in range(20):
        advance(d, a.time*1e-6*(i + 1)/20); print(f"{d.t*1e6:7.1f} us   {time.time() - t0:5.0f} s   {d.current()*1e3:.3g} mA", flush=True)
    for key, v in table(analyse(d)).items(): print(f"{key}: {v}")
    figure(d).savefig(a.out + ".png", dpi=150); open(a.out + ".npz", "wb").write(data_bytes(d)); print("saved", a.out + ".png,", a.out + ".npz")

if __name__ == "__main__": main()
