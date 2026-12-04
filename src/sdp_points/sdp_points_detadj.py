#!/usr/bin/env python3
"""sdp_points_detadj.py: the det-adj rule of sdp_points (encoding points and scalings at a state, every block).

  sdp_points_detadj.py SDP_JSON STATE OUT.json [--jobs N] [--prec BITS]

SDP_JSON is an SDP written by sdp_reencode --outputFormat json (pmp_info.json, block_data_<j>.json); STATE holds the dual
iterate as text (Y_matrix_<2j>.txt, Y_matrix_<2j+1>.txt). OUT.json is a points file for pmp2sdp/sdp_reencode
--encodingPointsFile: per block {"samplePoints", "sampleScalings"}, or null where a block keeps its points (a constant block,
or one whose zeros can't be found). Run by sdp_points; it needs python-flint and numpy (requirements.txt).

The rule. At the state, block j of size m: P_rs(x_k) = (V^T Y_rs V)_kk / s_k, each entry
interpolated (degree d = K - 1), D = det P, A = tr adj P (A = 1 for m = 1), lambda = D/A. The new points are the quantiles
(k - 1/2) d/(d+1), k = 1..K, of the balayage of lambda's zeros onto the positive half-line (N_D - N_A); the scalings are
1/lambda at the new points, evaluated from the sum-of-squares form of P (>= 0 by construction). Points are written as the doubles
found (exact decimal expansions), scalings to 80 digits. Ball arithmetic at BITS (default 1600).

--jobs N: one process per block, N at a time; a block whose process fails keeps its points (null), logged as "kept (resampling
failed: ...)". N = 1: the serial loop, which stops at the first failure. Output is the same either way.
"""
import argparse, ctypes, glob, json, math, os, pathlib, subprocess, sys, time
import numpy as np
import flint
from flint import acb, acb_poly, arb, arb_mat, arb_poly, fmpq, fmpz

ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
ap.add_argument('sdp_json'); ap.add_argument('state'); ap.add_argument('out')
ap.add_argument('--jobs', type=int, default=1)
ap.add_argument('--prec', type=int, default=1600)
ap.add_argument('--part', type=int, default=None, help=argparse.SUPPRESS)   # internal: the single block of a --jobs task
args = ap.parse_args()
PREC = args.prec
flint.ctx.prec = PREC


# --- numbers ---
def Q(s):
    """decimal string -> exact fmpq"""
    s = s.strip()
    neg = s.startswith('-')
    if s[0] in '+-':
        s = s[1:]
    e = 0
    if 'e' in s or 'E' in s:
        s, ex = s.lower().split('e')
        e = int(ex)
    if '.' in s:
        a, b = s.split('.')
    else:
        a, b = s, ''
    num = fmpz(int((a + b) or '0'))
    e -= len(b)
    v = fmpq(num) * (fmpq(10) ** e if e >= 0 else fmpq(1, fmpz(10) ** (-e)))
    return -v if neg else v


def A(q):
    """fmpq -> arb at the current precision"""
    return arb(q.p) / arb(q.q)


def AM(rows):
    return arb_mat(len(rows), len(rows[0]), [A(Q(s)) for r in rows for s in r])


def read_mat(path):
    with open(path) as f:
        r, c = map(int, f.readline().split())
        vals = f.read().split()
    return arb_mat(r, c, [A(Q(v)) for v in vals])


def sub(M, a, b, e):
    return arb_mat(e, e, [M[a * e + i, b * e + k] for i in range(e) for k in range(e)])


def interpolate(xs, vals):
    """Lagrange interpolation in ball arithmetic -> coefficient list, low to high (Newton form)"""
    n = len(xs)
    dd = list(vals)
    for lvl in range(1, n):
        for i in range(n - 1, lvl - 1, -1):
            dd[i] = (dd[i] - dd[i - 1]) / (xs[i] - xs[i - lvl])
    coef = [dd[n - 1]]
    for i in range(n - 2, -1, -1):
        new = [arb(0)] * (len(coef) + 1)
        for t, cval in enumerate(coef):
            new[t + 1] += cval
            new[t] -= cval * xs[i]
        new[0] += dd[i]
        coef = new
    return coef


# --- det and tr adj of a symmetric matrix of polynomials (matdet) ---
def det_poly(P):
    m = len(P)
    if m == 1:
        return P[0][0]
    if m == 2:
        return P[0][0] * P[1][1] - P[0][1] * P[1][0]
    if m == 3:
        a = P
        return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
    tot = None
    for j in range(m):
        minor = [[P[r][c] for c in range(m) if c != j] for r in range(1, m)]
        t = P[0][j] * det_poly(minor)
        tot = t if tot is None else (tot + t if j % 2 == 0 else tot - t)
    return tot


def tradj_poly(P):
    m = len(P)
    if m == 1:
        return arb_poly([1])
    if m == 2:
        return P[0][0] + P[1][1]
    if m == 3:
        a = P
        return (a[1][1] * a[2][2] - a[1][2] ** 2) + (a[0][0] * a[2][2] - a[0][2] ** 2) + (a[0][0] * a[1][1] - a[0][1] ** 2)
    tot = None
    for i in range(m):
        t = det_poly([[P[r][c] for c in range(m) if c != i] for r in range(m) if r != i])
        tot = t if tot is None else tot + t
    return tot


# --- zeros (poly_roots, then the fallback) ---
def poly_roots_flint(coef):
    """python-flint's acb_poly.roots(): roots as complex, and the largest root radius relative to the root's modulus"""
    flint.ctx.prec = PREC
    p = acb_poly([acb(c) for c in coef])
    r = p.roots()
    out = [complex(float(z.real.mid()), float(z.imag.mid())) for z in r]
    rad = max((float(z.real.rad()) + float(z.imag.rad())) / abs(w) for z, w in zip(r, out))
    return out, rad


# The fallback: python-flint's root loop has 32 iterations a level for degree <= 32, and on near-double zeros never
# isolates them at any precision. The same loop with 1024 iterations a level, up to 4 PREC, through ctypes on python-flint's own
# libflint (the calls SDPB's C++ port makes).
MAXITER_FB = 1024
_lib = ctypes.CDLL(glob.glob(os.path.join(os.path.dirname(flint.__file__), '..', 'python_flint.libs', 'libflint-*'))[0])
_lib._acb_vec_init.restype = ctypes.c_void_p
_lib._acb_vec_init.argtypes = [ctypes.c_long]
_lib._acb_vec_clear.argtypes = [ctypes.c_void_p, ctypes.c_long]
_lib._acb_vec_sort_pretty.argtypes = [ctypes.c_void_p, ctypes.c_long]
_lib.acb_poly_find_roots.restype = ctypes.c_long
_lib.acb_poly_find_roots.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_long, ctypes.c_long]
_lib.acb_poly_set_round.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_long]
_lib.acb_poly_set_coeff_acb.argtypes = [ctypes.c_void_p, ctypes.c_long, ctypes.c_void_p]
_lib.arb_load_str.restype = ctypes.c_int
_lib.arb_load_str.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
_lib.arf_get_d.restype = ctypes.c_double
_lib.arf_get_d.argtypes = [ctypes.c_void_p, ctypes.c_int]
_lib.mag_get_d.restype = ctypes.c_double
_lib.mag_get_d.argtypes = [ctypes.c_void_p]
for _f in ('acb_init', 'acb_clear', 'acb_poly_init', 'acb_poly_clear'):
    getattr(_lib, _f).argtypes = [ctypes.c_void_p]
ARB, ACB, POLY = 48, 96, 24          # sizeof(arb_struct), sizeof(acb_struct), sizeof(acb_poly_struct) in FLINT 3 (64-bit)
ARF_RND_NEAR = 4


def _hx(n):
    n = int(n)
    return ('-' if n < 0 else '') + format(abs(n), 'x')


def _dump(x):
    """an arb in arb_dump_str's format (exact)"""
    m, e = x.mid().man_exp() if x.mid() != 0 else (0, 0)
    r = x.rad()
    rm, re_ = r.man_exp() if r != 0 else (0, 0)
    return '%s %s %s %s' % (_hx(m), _hx(e) if m else '0', _hx(rm), _hx(re_) if rm else '0')


def find_roots_fb(coef):
    maxprec = 4 * PREC
    s, tmp, c = ctypes.create_string_buffer(POLY), ctypes.create_string_buffer(POLY), ctypes.create_string_buffer(ACB)
    _lib.acb_poly_init(s); _lib.acb_poly_init(tmp); _lib.acb_init(c)
    for i, x in enumerate(coef):
        assert _lib.arb_load_str(c, _dump(x).encode()) == 0
        _lib.acb_poly_set_coeff_acb(s, i, c)
    deg = len(coef) - 1
    while deg > 0 and coef[deg] == 0:
        deg -= 1
    roots = _lib._acb_vec_init(max(deg, 1))
    out = None
    try:
        rp = 32
        while True:
            _lib.acb_poly_set_round(tmp, s, rp)
            iso = _lib.acb_poly_find_roots(roots, tmp, None if rp == 32 else roots, MAXITER_FB, rp)
            if iso == deg:
                break
            rp *= 2
            if rp > maxprec:
                return None
        _lib._acb_vec_sort_pretty(roots, deg)
        z, rr = [], 0.0
        for i in range(deg):
            a = roots + i * ACB
            w = complex(_lib.arf_get_d(a, ARF_RND_NEAR), _lib.arf_get_d(a + ARB, ARF_RND_NEAR))
            z.append(w)
            rr = max(rr, (_lib.mag_get_d(a + 32) + _lib.mag_get_d(a + ARB + 32)) / abs(w))
        out = (z, rr)
    finally:
        _lib._acb_vec_clear(roots, max(deg, 1)); _lib.acb_poly_clear(s); _lib.acb_poly_clear(tmp); _lib.acb_clear(c)
    return out


ZNOTE = []


def roots_of(p):
    """the zeros of an arb_poly as complex; None if neither zero finder isolates them"""
    if p.degree() < 1:
        return []
    coef = [p[i] for i in range(p.degree() + 1)]
    try:
        return poly_roots_flint(coef)[0]
    except ValueError:
        pass
    r = find_roots_fb(coef)
    ZNOTE.append('fallback' if r is not None else 'failed')
    return None if r is None else r[0]


# --- the rule ---
def sqrt_up(b):
    s = np.sqrt(np.asarray(b, dtype=complex)); return np.where(s.imag < 0, -s, s)


def Nc(x, roots):
    if len(roots) == 0: return 0.0
    s = sqrt_up(roots); z = math.sqrt(x)
    return float(np.sum(np.angle(s - z) - np.angle(s + z)) / math.pi)


def quantiles(Nf, targets):
    out = []
    for t in targets:
        lo, hi = -80.0, 80.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if Nf(math.exp(mid)) < t: lo = mid
            else: hi = mid
        out.append(math.exp(0.5 * (lo + hi)))
    return out


def interp_inf(xs, vals, ki):
    # the degree-d polynomial with the given values at the finite points F and x^d coefficient vals[ki] (xs[ki] = inf)
    F = [k for k in range(len(xs)) if k != ki]
    p = arb_poly(interpolate([xs[k] for k in F], [vals[k] for k in F]))
    om = arb_poly([1])
    for k in F:
        om = om * arb_poly([-xs[k], 1])
    return p + vals[ki] * om


def block_points(j, info_j, bd, d0):
    """the new points and scalings of block j, or None (the block keeps its points); prints one line"""
    m = info_j['dim']
    xs = [None if s == 'inf' else A(Q(s)) for s in info_j['samplePoints']]   # None: x = inf
    sc = [A(Q(s)) for s in info_j['reducedSampleScalings']]
    Ve = AM(bd['bilinear_bases_even'])
    Vo = AM(bd['bilinear_bases_odd']) if bd['bilinear_bases_odd'] else arb_mat(0, len(bd['bilinear_bases_even'][0]))
    K = len(xs); d = K - 1
    kinf = [k for k in range(K) if xs[k] is None]
    ends_in = bool(kinf) or any(x is not None and x == 0 for x in xs)
    if d == 0:                                        # a constant block: nothing to place (null keeps it)
        print('block %2d m=%d d=%d: kept' % (j, m, d)); return None
    Ye = read_mat(d0 / ('Y_matrix_%d.txt' % (2 * j)))
    Yo = read_mat(d0 / ('Y_matrix_%d.txt' % (2 * j + 1))) if Vo.nrows() else None
    P = [[None] * m for _ in range(m)]
    for a in range(m):
        for b in range(a, m):
            Ge = Ve.transpose() * sub(Ye, a, b, Ve.nrows()) * Ve
            Go = Vo.transpose() * sub(Yo, a, b, Vo.nrows()) * Vo if Vo.nrows() else None
            vals = [(Ge[k, k] + (Go[k, k] if Go is not None else 0)) / sc[k] for k in range(K)]
            P[a][b] = P[b][a] = arb_poly(interpolate(xs, vals)) if not kinf else interp_inf(xs, vals, kinf[0])
    D, Aj = det_poly(P), tradj_poly(P)
    ZNOTE.clear()
    rD, rA = roots_of(D), roots_of(Aj)
    if rD is None or rA is None:                     # the guard: the block keeps its points
        print('block %2d m=%d d=%d: kept (zero finder failed)' % (j, m, d), flush=True); return None
    if ZNOTE: print('block %2d: zero finder fallback (%s)' % (j, ', '.join(ZNOTE)), flush=True)
    targets = [(k - 0.5) * d / (d + 1) for k in range(1, K + 1)]
    pts = quantiles(lambda x: Nc(x, rD) - Nc(x, rA), targets)
    assert all(b > a for a, b in zip(pts, pts[1:])), (j, 'points not increasing')
    pq = [fmpq(*x.as_integer_ratio()) for x in pts]
    if not ends_in:
        qe = [[Ve[a, l] / sc[l].sqrt() for l in range(K)] for a in range(Ve.nrows())]
        qo = [[Vo[a, l] / (sc[l] * xs[l]).sqrt() for l in range(K)] for a in range(Vo.nrows())]

    def sos(ve, vo, fo):
        # P = q_e^T Y_e q_e + fo q_o^T Y_o q_o block by block
        M = [[None] * m for _ in range(m)]
        ee, eo = len(ve), len(vo)
        for a in range(m):
            for b in range(m):
                t = sum((ve[i] * Ye[a * ee + i, b * ee + k] * ve[k] for i in range(ee) for k in range(ee)), arb(0))
                if eo:
                    t += fo * sum((vo[i] * Yo[a * eo + i, b * eo + k] * vo[k] for i in range(eo) for k in range(eo)), arb(0))
                M[a][b] = t
        return M

    def P_sos(xa):
        if ends_in:
            return P_sos_ends(xa)
        lag = []
        for l in range(K):
            v = arb(1)
            for i2 in range(K):
                if i2 != l:
                    v *= (xa - xs[i2]) / (xs[l] - xs[i2])
            lag.append(v)
        ve = [sum((qe[a][l] * lag[l] for l in range(K)), arb(0)) for a in range(len(qe))]
        vo = [sum((qo[a][l] * lag[l] for l in range(K)), arb(0)) for a in range(len(qo))]
        return sos(ve, vo, xa)

    def q_sub(V, par):
        # the e basis polynomials of parity par from e usable points of the current SDP (finite, weight > 0), spread over
        # them evenly by index (the usable point round(a (n - 1) / (e - 1)) for a = 0..e-1): (subset points, values q_a(x_s),
        # barycentric weights)
        e = V.nrows()
        use = [l for l in range(K) if xs[l] is not None and not (par == 1 and xs[l] == 0)]
        idx = [use[0 if e == 1 else int(round(a * (len(use) - 1) / (e - 1)))] for a in range(e)]
        xsub = [xs[l] for l in idx]
        qv = [[V[a, l] / (sc[l] * (xs[l] if par else 1)).sqrt() for l in idx] for a in range(e)]
        bw = []
        for a in range(e):
            p = arb(1)
            for b in range(e):
                if b != a:
                    p *= xsub[a] - xsub[b]
            bw.append(1 / p)
        return xsub, qv, bw

    def q_at(sb, xa):
        xsub, qv, bw = sb
        e = len(xsub)
        out = []
        for a in range(e):
            t = arb(0)
            for l in range(e):
                c = bw[l]
                for b in range(e):
                    if b != l:
                        c *= xa - xsub[b]
                t += qv[a][l] * c
            out.append(t)
        return out
    subs = {}

    def P_sos_ends(xa):
        # an SDP with a current point at 0 or inf: P at xa from e-point subsets of the usable points
        if not subs:
            subs[0] = q_sub(Ve, 0)
            if Vo.nrows():
                subs[1] = q_sub(Vo, 1)
        ve = q_at(subs[0], xa)
        vo = q_at(subs[1], xa) if Vo.nrows() else []
        return sos(ve, vo, xa)

    scal = []
    for x in pq:
        xa = A(x)
        Mv = P_sos(xa)
        if m == 1:
            Dv, Av = Mv[0][0], arb(1)
        elif m == 2:
            Dv, Av = Mv[0][0] * Mv[1][1] - Mv[0][1] * Mv[1][0], Mv[0][0] + Mv[1][1]
        else:
            Dv, Av = D(xa), Aj(xa)
        s = 1 / Dv if m == 1 else Av / Dv
        assert s > 0, (j, 'non-positive scaling at', float(x.p) / float(x.q), 'point', pq.index(x), 'of', len(pq))
        scal.append(s.mid().str(80, radius=False))
    near = min((z for z in rD if z.real > 0), key=lambda z: abs(z.imag) / z.real, default=None)
    print('block %2d m=%d d=%d: points %.3g .. %.3g; zero of det nearest the half-line %s' % (
        j, m, d, pts[0], pts[-1], '%.6g%+.2ei' % (near.real, near.imag) if near else '-'), flush=True)
    return dict(samplePoints=[A(q).mid().str(120, radius=False) for q in pq], sampleScalings=scal)


sd, d0, outp = pathlib.Path(args.sdp_json), pathlib.Path(args.state), args.out
info = json.loads((sd / 'pmp_info.json').read_text())


def run_block(j):
    return block_points(j, info[j], json.loads((sd / ('block_data_%d.json' % j)).read_text()), d0)


if args.part is not None:                            # one block of a --jobs run
    json.dump([(args.part, run_block(args.part))], open(outp + '.part%d' % args.part, 'w'))
    sys.exit(0)

if args.jobs > 1:
    todo, running, failed = list(range(len(info))), {}, []
    base = [sys.executable, os.path.abspath(__file__), args.sdp_json, args.state, outp, '--prec', str(PREC)]
    while todo or running:
        while todo and len(running) < args.jobs:
            j = todo.pop(0)
            running[j] = subprocess.Popen(base + ['--part', str(j)], stdout=open(outp + '.log%d' % j, 'w'),
                                          stderr=subprocess.STDOUT)
        for j, p in list(running.items()):
            if p.poll() is not None:
                if p.returncode != 0:
                    failed.append(j)
                del running[j]
        time.sleep(0.05)
    out = [None] * len(info)
    for j in range(len(info)):
        txt = open(outp + '.log%d' % j).read()
        if j in failed:
            last = [l for l in txt.splitlines() if l.strip()][-1:] or ['?']
            print('block %2d: kept (resampling failed: %s)' % (j, last[0][:200]), flush=True)
            continue
        sys.stdout.write(txt)
        for jj, e in json.load(open(outp + '.part%d' % j)):
            out[jj] = e
    for j in range(len(info)):
        for f in (outp + '.log%d' % j, outp + '.part%d' % j):
            if os.path.exists(f):
                os.remove(f)
    msg = '(%d workers, %d blocks kept after a failure: %s)' % (args.jobs, len(failed), failed)
else:
    out = [run_block(j) for j in range(len(info))]
    msg = '(serial)'
json.dump(out, open(outp, 'w'))
print('written', outp, 'rule det-adj', msg)
