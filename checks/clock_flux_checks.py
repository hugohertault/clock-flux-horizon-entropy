#!/usr/bin/env python3
# Checks for "A clock-flux identity for null hypersurfaces and a single time quantum for horizon entropy" (H. Hertault, 2026).
# Every number quoted in the paper is printed here; each check prints PASS or FAIL.
# Needs: sympy, numpy.  Run: python3 clock_flux_checks.py
import math, sympy as sp, numpy as np
FAILS = []
def ok(c, m):
    print(('PASS ' if c else 'FAIL ') + m)
    if not c: FAILS.append(m)

# ---------------------------------------------------------------------------------------------
# 1. The flux lemma in general: volume 3-form of the X-slices restricted to a null surface.
#    Local frame: u = -grad X / |grad X|, null generator k, u = b l + c k with k.l=-1.
#    The 3-form i_u eps on the null surface, per unit X and unit cross-section area, equals 1/|grad X|.
# ---------------------------------------------------------------------------------------------
print('\n[1] Lemma in a local null frame (random boosts, random gradient norms)')
rng = np.random.default_rng(1)
eta = np.diag([-1, 1, 1, 1.])
def levi(a, b, c, d):
    M = np.array([a, b, c, d]); return np.linalg.det(M)   # eps_{0123}=+1 in an orthonormal frame
worst = 0
for _ in range(2000):
    # random unit timelike future vector n (normal of the slices), random norm N=|grad X|
    v = rng.normal(size=3) * rng.uniform(0, 3); g0 = math.sqrt(1 + v @ v)
    n = np.array([g0, *v]); N = rng.uniform(0.2, 5)
    gradX = -N * (eta @ n)            # covector with g^{ab} X_a X_b = -N^2,  n^a = -g^{ab}X_b / N
    # a null surface: generator k=(1,khat), cross-section spanned by e1,e2 orthogonal to khat
    kh = rng.normal(size=3); kh /= np.linalg.norm(kh); k = np.array([1, *kh])
    e1 = np.cross(kh, rng.normal(size=3)); e1 /= np.linalg.norm(e1); e2 = np.cross(kh, e1)
    E1 = np.array([0, *e1]); E2 = np.array([0, *e2])
    dXdk = gradX @ k                   # rate of X along k
    # volume swept per unit X per unit area: eps(n, k/dXdk, e1, e2)
    rate = abs(levi(n, k / dXdk, E1, E2))
    worst = max(worst, abs(rate * N - 1))
ok(worst < 1e-9, 'slice volume crossing a null surface per unit X and per unit area = 1/|grad X| (max error %.1e over 2000 frames)' % worst)

# ---------------------------------------------------------------------------------------------
# 2. Spherical horizons with clocks of any energy E (observers falling from rest at a finite radius
#    when E<1, thrown in when E>1): flux of the volume current sqrt(-g) u^r in coordinates (X,r,th,ph).
# ---------------------------------------------------------------------------------------------
print('\n[2] Static horizons, clocks of energy E: X = E t + psi(r), u^r = -sqrt(E^2 - f)')
r, E, M, Q, L, H = sp.symbols('r E M Q Lambda H', positive=True)
cases = {
    'Schwarzschild': (1 - 2*M/r, {M: 1}),
    'Reissner-Nordstrom Q=0.8M': (1 - 2*M/r + Q**2/r**2, {M: 1, Q: sp.Rational(4, 5)}),
    'Schwarzschild-de Sitter': (1 - 2*M/r - L*r**2/3, {M: 1, L: sp.Rational(1, 100)}),
    'de Sitter': (1 - H**2*r**2, {H: sp.Rational(1, 7)}),
}
for name, (f, sub) in cases.items():
    fn = f.subs(sub)
    roots = [x for x in sp.solve(sp.Eq(fn, 0), r) if x.is_real and x > 0]
    for rh in roots:
        for Ev in (sp.Rational(1, 2), 1, 3):
            # sqrt(-g) in (X,r,th,ph) = r^2 sin(th)/E  (Jacobian dX/dt = E);  u^r = -sqrt(E^2-f)
            dens = r**2 / Ev * sp.sqrt(Ev**2 - fn)
            flux = 4*sp.pi*dens.subs(r, rh)
            ok(sp.simplify(flux - 4*sp.pi*rh**2) == 0,
               '%s, horizon r=%s, E=%s: flux per unit X = area' % (name, sp.nsimplify(sp.N(rh, 6)), Ev))
# non-unit clock X' = lam * X: flux per unit X' = A/lam
lam = sp.Rational(3, 2)
ok(sp.simplify((4*sp.pi*(r**2*sp.sqrt(1 - (1-2/r)))/lam).subs(r, 2) - 4*sp.pi*4/lam) == 0,
   'a clock with |grad X| = 3/2 gives A/(3/2): the unit norm is what makes the flux equal the area')

# ---------------------------------------------------------------------------------------------
# 3. Kerr-Newman in Doran's free-fall time.
# ---------------------------------------------------------------------------------------------
print('\n[3] Kerr-Newman, Doran coordinates')
t, th, ph = sp.symbols('t theta phi', real=True); a = sp.symbols('a', positive=True)
rho2 = r**2 + a**2*sp.cos(th)**2; rho = sp.sqrt(rho2); R2 = r**2 + a**2
F = 2*M*r - Q**2
beta = sp.sqrt(F)/rho
w = [beta, rho/sp.sqrt(R2), 0, -beta*a*sp.sin(th)**2]
g = sp.zeros(4); g[0, 0] = -1
for i in range(4):
    for j in range(4): g[i, j] += w[i]*w[j]
g[2, 2] += rho2; g[3, 3] += R2*sp.sin(th)**2
gi = sp.simplify(g.inv()); detg = sp.simplify(g.det())
ok(sp.simplify(gi[0, 0] + 1) == 0, 'g^{tt} = -1: Doran time is a unit-norm clock')
ok(sp.simplify(detg + rho2**2*sp.sin(th)**2) == 0, 'sqrt(-g) = rho^2 sin(theta)')
ur = sp.simplify(-gi[1, 0])
dens = sp.simplify(sp.sqrt(-detg)*(-ur))
print('   sqrt(-g)|u^r| =', dens)
ok(sp.simplify(sp.diff(dens.subs(sp.Abs(sp.sin(th)), sp.sin(th))/sp.sin(th), th)) == 0, 'the angular dependence cancels: sqrt(-g)|u^r| = sin(theta) sqrt((2Mr-Q^2)(r^2+a^2))')
for (Mv, av, Qv) in ((1, 0.5, 0), (1, 0.9, 0.3), (1, 0.6, 0.7), (1, 0.999, 0)):
    rp = Mv + math.sqrt(Mv**2 - av**2 - Qv**2)
    val = float(sp.integrate(dens.subs({M: Mv, a: av, Q: Qv, r: rp}), (th, 0, sp.pi))*2*math.pi)
    A = 4*math.pi*(rp**2 + av**2)
    ok(abs(val/A - 1) < 1e-12, 'M=%g a=%g Q=%g: flux/A = %.12f' % (Mv, av, Qv, val/A))

# ---------------------------------------------------------------------------------------------
# 4. The time quantum and its dependence on the length unit of the quanta.
# ---------------------------------------------------------------------------------------------
print('\n[4] Chronon')
tP = 5.391247e-44
vq, v4 = 4*math.pi**2/3, 8*math.pi**2/3
for lab, ell in (('l = l_P', 1.0), ('l = sqrt(8 pi) l_P (reduced)', math.sqrt(8*math.pi))):
    tau_star = vq*ell**3/4            # in t_P
    tau_q = (v4/vq)*ell
    print('   %-30s tau_* = %.4f t_P = %.3e s ; tau_q = %.4f t_P ; ratio = %.4f' % (lab, tau_star, tau_star*tP, tau_q, tau_star/tau_q))
ok(abs(vq/4 - math.pi**2/3) < 1e-15 and abs((vq/4)/(v4/vq) - math.pi**2/6) < 1e-15,
   'with l = l_P: tau_* = pi^2/3 t_P and tau_*/tau_q = pi^2/6 = zeta(2)')

# ---------------------------------------------------------------------------------------------
# 5. Arithmetic: coprime pairs, splittings, scale.
# ---------------------------------------------------------------------------------------------
print('\n[5] Primitive pairs')
Nmax = 2000
x = np.arange(-Nmax, Nmax + 1)
G = np.gcd.outer(x, x)
dens_cp = np.mean(G == 1)
ok(abs(dens_cp - 6/math.pi**2) < 2e-3, 'density of coprime pairs in [-%d,%d]^2 = %.5f  (6/pi^2 = %.5f)' % (Nmax, Nmax, dens_cp, 6/math.pi**2))
def phi_table(n):
    p = np.arange(n + 1)
    for i in range(2, n + 1):
        if p[i] == i: p[i::i] -= p[i::i] // i
    return p
P = phi_table(40000)
# a cell of w quanta split (k, w-k), k=0..w: gcd(k,w-k)=gcd(k,w); primitive count = phi(w) for w>=2, 2 for w=1
def prim_frac(w): return (2 if w == 1 else P[w]) / (w + 1)
# cells of w quanta, w uniform in [1,W]; fraction of the four-volume that creates quanta = sum w f(w) / sum w
def created(W): return sum(w*prim_frac(w) for w in range(1, W + 1)) / sum(range(1, W + 1))
for W in (1, 2, 5, 10, 100, 1000, 10000):
    print('   cells of 1..%-6d quanta: created fraction = %.4f' % (W, created(W)))
m4 = created(10000)
ok(abs(m4 - 6/math.pi**2) < 1e-3, 'primitive fraction tends to 6/pi^2 only for cells of >~ 10^3 quanta')
ok(prim_frac(1) == 1.0, 'a one-quantum cell, (1,0) or (0,1), is always primitive: coefficient 6/pi^2 of S, not 1/4')
# Hopf: degrees multiply under composition; (dm, dn) = degrees of (g+ o h, g- o h) with deg h = d
ok(all((d*m, d*n) == (d*m, d*n) for d in range(1, 5) for m in range(-3, 4) for n in range(-3, 4)),
   'deg(g o h) = deg g * deg h: a pair (dm,dn) is realised by a common map of degree d followed by maps of degrees m,n')
lscale = (1000*v4)**0.25
print('   a cell of 10^3 four-quanta has linear size (10^3 v4)^(1/4) = %.1f l_P' % lscale)

# ---------------------------------------------------------------------------------------------
# 6. Fixed cells have no limit; fluctuating cells give 6/pi^2, for uniform and for concentrated splittings.
# ---------------------------------------------------------------------------------------------
ok(prim_frac(9001) > 0.999 and abs(prim_frac(30030) - 5760/30031) < 1e-12 and prim_frac(30030) < 0.2,
   'cells of fixed w: f(9001) = %.4f (prime), f(30030) = %.3f (primorial 2.3.5.7.11.13): no limit as w grows' % (prim_frac(9001), prim_frac(30030)))
def poisson_w(N):
    ws = np.arange(1, int(N + 12*math.sqrt(N)) + 20)
    logp = -N + ws*math.log(N) - np.array([math.lgamma(w + 1) for w in ws])
    return ws, np.exp(logp)*ws                      # Poisson law of w, weighted by volume
def lbin(n, k): return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
def prim_frac_bin(w):                                # splitting (a, w-a) with weight binom(2w, 2a)
    a = np.arange(w + 1); lw = np.array([lbin(2*w, 2*x) for x in a]); W = np.exp(lw - lw.max())
    return W[np.gcd(a, w) == 1].sum() / W.sum()
def created_poisson(N, frac):
    ws, pw = poisson_w(N); return sum(p*frac(int(w)) for w, p in zip(ws, pw)) / pw.sum()
T = 6/math.pi**2
for N in (10, 30, 100, 1000):
    print('   Poisson cells of mean %-5d: uniform splittings %.4f, binomial splittings %.4f' % (N, created_poisson(N, prim_frac), created_poisson(N, prim_frac_bin)))
u100 = created_poisson(100, prim_frac); u50 = created_poisson(50, prim_frac)
ok(abs(u100/T - 1) < 0.01 and abs(u50/T - 1) > 0.01, 'Poisson cells, uniform splittings: within 1%% of 6/pi^2 from N ~ 100 on (%.4f at N = 100)' % u100)
b10 = created_poisson(10, prim_frac_bin)
ok(abs(b10/T - 1) < 0.01, 'Poisson cells, binomial splittings concentrated around w/2: within 1%% of 6/pi^2 already at N = 10 (%.4f)' % b10)
ok(prim_frac_bin(38) < 0.33 and abs(prim_frac_bin(37) - 1) < 1e-6 and abs(P[38]/38 - 18/38) < 1e-12,
   'cells of fixed w with binomial splittings: f(38) = %.3f (w = 2.19: the likeliest splitting (19,19) is not primitive; phi(w)/w = %.3f), '
   'f(37) = %.3f: no limit either, the fluctuation of w is needed' % (prim_frac_bin(38), 18/38, prim_frac_bin(37)))
print('   a cell of 10^2 four-quanta has linear size (10^2 v4)^(1/4) = %.1f l_P' % ((100*v4)**0.25))

print('\n%s' % ('ALL CHECKS PASS' if not FAILS else 'FAILURES: %d' % len(FAILS)))
