#!/usr/bin/env python3
"""Search for the fastest accurate christoffel() (OpenACC_cli/cuda_ray.h).

christoffel() returns  ch[i] = dv^i/dlambda = -Gamma^i_jk v^j v^k  for the Kerr-Newman metric in
Boyer-Lindquist coordinates.  This script derives it once and then writes it out many ways, so
that a GPU benchmark (OpenACC_cli/tests/bench_christoffel.cpp) can pick the best one.

Derivation.  The metric is written with the atoms Sigma = r^2 + a^2 cos^2, Delta = r^2 - rs r +
a^2 + Q^2, s = sin(theta), c = cos(theta) kept as symbols, and its inverse in closed form (the
(t, phi) block has determinant -Delta sin^2).  Derivatives go through the chain rule
(d_r Sigma = 2r, d_r Delta = 2r - rs, d_theta Sigma = -2 a^2 s c, d_theta s = c, d_theta c = -s),
so Sigma and Delta are never expanded.  Every ch[i] is then a Laurent polynomial in these atoms:
the only divisions left are 1/Sigma, 1/Delta and 1/sin(theta), computed once per call.

Variants (the search space), each a choice of
  basis     which form of the polynomial is optimized:
              SD     Sigma, Delta and their reciprocals as atoms
              SDx    positive powers of Sigma, Delta expanded, reciprocals kept
            and a trig reduction: none, c2 (cos^2 -> 1 - sin^2), s2 (sin^2 -> 1 - cos^2)
  optimizer how the straight-line code is found:
              sympy  sympy.cse          symengine  symengine.cse
              O1/O2/O3  FORM's optimizer (Horner schemes + CSE; O3 is a Monte Carlo tree search
                        over Horner orders, run with several settings)
  dispatch  'gen' one body for every spin; 'a0' an extra a = 0 body (Reissner-Nordstrom),
            chosen at run time on hole.a == 0 (the same for every thread: no divergence)

Outputs:
  OpenACC_cli/tests/christoffel_variants.h   every variant as a struct CH_<name> with
                                              template eval(hole, x, v, ch), the X-macro
                                              CHRISTOFFEL_VARIANTS(X) and an op-count table
  <states dir>/states.bin, ref.bin            test states and their 40-digit reference values

Usage (from the repository root):
  pixi run python tools/gen_christoffel.py [--states DIR] [--quick] [--only NAME,...]
  pixi run python tools/gen_christoffel.py --emit NAME       print one variant's body as C++
  pixi run python tools/gen_christoffel.py --install NAME    put variant NAME, as benchmarked (read
                                                             from christoffel_variants.h), into
                                                             christoffel() in cuda_ray.h
FORM: tools/form/form (static binary from github.com/form-dev/form releases, v5.0.2).
"""
import argparse
import random
import re
import struct
import subprocess
import sys
import tempfile
import textwrap
import time
from pathlib import Path

import mpmath
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
FORM = ROOT / "tools" / "form" / "form"
CUDA_RAY = ROOT / "OpenACC_cli" / "cuda_ray.h"
OUT_H = ROOT / "OpenACC_cli" / "tests" / "christoffel_variants.h"
OUT_HAM = ROOT / "OpenACC_cli" / "tests" / "hamiltonian_variants.h"

r, s, c, a, Q, rs, S, Dl = sp.symbols("r s c a Q rs S D")
iS, iD, i_s, i_r = sp.symbols("iS iD isn ir")
v = sp.symbols("v0 v1 v2 v3")
pm = sp.symbols("p0 p1 p2 p3")   # covariant momentum (Hamiltonian form)
ATOMS_ORDER = [r, s, c, a, Q, rs, S, Dl, iS, iD, i_s, i_r, *v, *pm]


# ---------------------------------------------------------------------------------------------
# Derivation
# ---------------------------------------------------------------------------------------------

def derive(a_):
    """[ch0..ch3] as expanded Laurent polynomials in r, s, c, S, D (negative powers allowed)."""
    M = rs * r - Q**2                       # r^2 + a^2 - Delta
    A = (r**2 + a_**2) ** 2 - Dl * a_**2 * s**2
    g = sp.zeros(4, 4)
    g[0, 0] = (Dl - a_**2 * s**2) / S
    g[1, 1] = -S / Dl
    g[2, 2] = -S
    g[3, 3] = -s**2 * A / S
    g[0, 3] = g[3, 0] = a_ * s**2 * M / S
    gi = sp.zeros(4, 4)
    gi[0, 0] = A / (S * Dl)
    gi[0, 3] = gi[3, 0] = a_ * M / (S * Dl)
    gi[3, 3] = -(Dl - a_**2 * s**2) / (S * Dl * s**2)
    gi[1, 1] = -Dl / S
    gi[2, 2] = -1 / S

    def d(f, k):
        if k == 1:
            return sp.diff(f, r) + sp.diff(f, S) * 2 * r + sp.diff(f, Dl) * (2 * r - rs)
        if k == 2:
            return sp.diff(f, s) * c - sp.diff(f, c) * s + sp.diff(f, S) * (-2 * a_**2 * s * c)
        return 0

    dg = [[[d(g[l, m], k) for m in range(4)] for l in range(4)] for k in range(4)]
    # Hamiltonian form, H = 1/2 g^ab p_a p_b:  x'^i = g^il p_l,  p'_k = -1/2 d_k g^ab p_a p_b
    # (k = r, theta; p_t and p_phi are conserved).  Hgi: the inverse metric entries and their
    # r and theta derivatives, the two-stage form's first stage.
    GI = [(0, 0), (0, 3), (3, 3), (1, 1), (2, 2)]
    Hgi = {}
    for i_, j_ in GI:
        Hgi[f"G{i_}{j_}"] = gi[i_, j_]
    for k_, kn in ((1, "r"), (2, "q")):
        for i_, j_ in GI:
            Hgi[f"dG{i_}{j_}{kn}"] = d(gi[i_, j_], k_)
    Hgi = {k_: sp.expand(e) for k_, e in Hgi.items()}
    H = [sum(gi[i_, l_] * pm[l_] for l_ in range(4)) for i_ in range(4)]
    for kn in ("r", "q"):
        H.append(-sp.Rational(1, 2) * sum((1 if i_ == j_ else 2) * Hgi[f"dG{i_}{j_}{kn}"] * pm[i_] * pm[j_] for i_, j_ in GI))
    H = [sp.expand(e) for e in H]
    derive.g = g
    # first-kind contraction L_l = sum_jk (d_j g_lk - 1/2 d_l g_jk) v^j v^k, so ch^i = -g^il L_l
    L = []
    for l in range(4):
        inner = 0
        for j in range(4):
            for k in range(4):
                inner += (dg[j][l][k] - sp.Rational(1, 2) * dg[l][j][k]) * v[j] * v[k]
        L.append(sp.expand(inner))
    if a_ == 0:   # Sigma = r^2: substitute, so its powers cancel against r (1/r becomes an atom)
        L = [sp.expand(e.subs(S, r**2)) for e in L]
        gi = gi.subs(S, r**2)
        dg = [[[sp.sympify(e).subs(S, r**2) for e in row] for row in mat] for mat in dg]
        H = [sp.expand(e.subs(S, r**2)) for e in H]
        Hgi = {k_: sp.expand(e.subs(S, r**2)) for k_, e in Hgi.items()}
    derive.H = H
    derive.Hgi = Hgi
    derive.L = L
    derive.gi = gi
    out = []
    for i in range(4):
        acc = 0
        for l in range(4):
            if gi[i, l] == 0:
                continue
            inner = 0
            for j in range(4):
                for k in range(4):
                    inner += (dg[j][l][k] - sp.Rational(1, 2) * dg[l][j][k]) * v[j] * v[k]
            acc += -gi[i, l] * inner
        out.append(sp.expand(acc))
    return out


def sub_defs(e, a_):
    return e.subs({S: r**2 + a_**2 * c**2, Dl: r**2 - rs * r + a_**2 + Q**2})


# ---------------------------------------------------------------------------------------------
# Bases
# ---------------------------------------------------------------------------------------------

def laurent_to_atoms(e):
    """Map negative powers of S, D, s to the reciprocal atoms iS, iD, is."""
    terms = []
    for t in sp.Add.make_args(sp.expand(e)):
        coeff, rest = t.as_coeff_Mul()
        pw = rest.as_powers_dict()
        m = coeff
        for b, k in pw.items():
            if b in (S, Dl, s, r) and k < 0:
                m *= {S: iS, Dl: iD, s: i_s, r: i_r}[b] ** (-k)
            else:
                m *= b**k
        terms.append(m)
    return sp.Add(*terms)


def atoms_to_laurent(e):
    return sp.expand(e.subs({iS: 1 / S, iD: 1 / Dl, i_s: 1 / s, i_r: 1 / r}))


def reduce_trig(e, mode):
    """c2: c^k -> c^(k%2) (1-s^2)^(k//2); s2: s^k (k >= 2) -> s^(k%2) (1-c^2)^(k//2)."""
    if mode == "none":
        return e
    x, y = (c, s) if mode == "c2" else (s, c)
    out = []
    for t in sp.Add.make_args(sp.expand(e)):
        pw = t.as_powers_dict().get(x, 0)
        if pw >= 2:
            t = t / x**pw * x ** (pw % 2) * (1 - y**2) ** (pw // 2)
        out.append(t)
    return sp.expand(sp.Add(*out))


def make_basis(chs, a_, basis, trig):
    res = []
    for e in chs:
        if basis == "SDx":   # expand positive powers of S, D; keep reciprocals
            e = laurent_to_atoms(e)
            e = sp.expand(e.subs({S: r**2 + a_**2 * c**2, Dl: r**2 - rs * r + a_**2 + Q**2}))
            e = atoms_to_laurent(e)
        e = reduce_trig(e, trig)
        res.append(laurent_to_atoms(e))
    return res


# ---------------------------------------------------------------------------------------------
# Optimizers -> list of (lhs, rhs C++ string) assignments plus the four outputs
# ---------------------------------------------------------------------------------------------

CNAME = {r: "x[1]", s: "sn", c: "cs", a: "a", Q: "Q", rs: "rs", S: "Sg", Dl: "Dl", iS: "iSg", iD: "iDl", i_s: "isn", i_r: "ir",
         v[0]: "v[0]", v[1]: "v[1]", v[2]: "v[2]", v[3]: "v[3]",
         pm[0]: "p[0]", pm[1]: "p[1]", pm[2]: "p[2]", pm[3]: "p[3]"}


def fix_c(code):
    """sympy/FORM C text -> FP-safe C++: pow -> pown, rational literals -> FP constants."""
    code = re.sub(r"\bpow\(", "pown(", code)
    code = re.sub(r"(\d+)\.0*/(\d+)\.0*\b", r"FP(\1.0/\2.0)", code)          # sympy 1.0/2.0
    code = re.sub(r"(\d+)\./(\d+)\.", r"FP(\1.0/\2.0)", code)                 # FORM 1./2.
    code = re.sub(r"(?<![\w.])(\d+)\.(?![\d/])", r"FP(\1)", code)              # FORM 2.
    return code


def opt_sympy(exprs, use_symengine=False, prefix="w", extra=None):
    if use_symengine:
        import symengine as se
        repl, red = se.cse([se.sympify(e) for e in exprs])
        loc = {str(k_): k_ for k_ in ATOMS_ORDER + list(sp.symbols("L0 L1 L2 L3"))}
        loc.update({str(k_): k_ for k_ in (extra or {})})
        loc.update({str(k): sp.Symbol(str(k)) for k, _ in repl})
        repl = [(sp.sympify(str(k), locals=loc), sp.sympify(str(x), locals=loc)) for k, x in repl]
        red = [sp.sympify(str(x), locals=loc) for x in red]
    else:
        repl, red = sp.cse(exprs, symbols=sp.numbered_symbols("w"), optimizations="basic")
    sub = {k: sp.Symbol(nm) for k, nm in CNAME.items()}
    sub.update(extra or {})
    for n, (k, x) in enumerate(repl):
        sub[k] = sp.Symbol(f"{prefix}{n + 1}")
    names = sub
    lines = []
    for k, x in repl:
        lines.append((str(names[k]), fix_c(sp.ccode(x.xreplace(sub), user_functions={}))))
    outs = [fix_c(sp.ccode(x.xreplace(sub))) for x in red]
    return lines, outs


FORM_SYM = {r: "xr", s: "xs", c: "xc", a: "xa", Q: "xQ", rs: "xrs", S: "xS", Dl: "xD", iS: "xiS", iD: "xiD",
            i_s: "xis", i_r: "xir", v[0]: "xv0", v[1]: "xv1", v[2]: "xv2", v[3]: "xv3",
            pm[0]: "xp0", pm[1]: "xp1", pm[2]: "xp2", pm[3]: "xp3"}


def opt_form(exprs, level):
    """level: 'O1', 'O2', or 'O3' plus FORM options, e.g. 'O3,mctsconstant=0.5,mctsnumexpand=3000'."""
    syms = list(FORM_SYM.values())
    nT = len(exprs)
    Ts = ",".join(f"T{i}" for i in range(nT))
    body = " + ".join(f"T{i}*({str(e.xreplace({k: sp.Symbol(nm) for k, nm in FORM_SYM.items()})).replace('**', '^')})"
                      for i, e in enumerate(exprs))
    prog = (f"Symbols {','.join(syms)},{Ts};\nExtraSymbols,array,w;\nLocal F = {body};\n"
            f"Bracket {Ts};\nFormat {level};\nFormat C;\n.sort\n#optimize F\n#write <out.c> \"%O\"\n"
            f"#write <out.c> \"F = %E;\", F\n.end\n")
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "ch.frm"
        p.write_text(prog)
        res = subprocess.run([str(FORM), "-q", str(p)], capture_output=True, text=True, cwd=td, timeout=3600)
        out_c = Path(td) / "out.c"
        txt = out_c.read_text() if out_c.exists() else ""
    if "F =" not in txt:
        raise RuntimeError("FORM failed:\n" + txt[-3000:] + res.stderr[-2000:])
    stmts = re.sub(r"\s+", "", txt).split(";")   # FORM wraps long lines
    back = {nm: CNAME[k] for k, nm in FORM_SYM.items()}
    pat = re.compile(r"\b(" + "|".join(sorted(back, key=len, reverse=True)) + r")\b")

    def tr(x):
        x = pat.sub(lambda m: back[m.group(1)], x)
        x = re.sub(r"w\[(\d+)\]", r"w\1", x)
        return fix_c(x)

    lines, final = [], None
    for st in stmts:
        if not st or "=" not in st:
            continue
        lhs, rhs = st.split("=", 1)
        if lhs == "F":
            final = rhs
        elif lhs.startswith("w["):
            lines.append((tr(lhs), tr(rhs)))
    # final: + T0*w1 + T1*(...) ... ; split per T
    # final: a sum of terms, each with exactly one tag T<k> as a factor (T0*w1, -iS*T4, T2*(...));
    # split at top-level + and -, and collect each term without its tag into output k
    terms, depth, cur = [], 0, ""
    for ch_ in final:
        if ch_ in "+-" and depth == 0 and cur and cur[-1] not in "*/(^":
            terms.append(cur)
            cur = ""
        depth += ch_ == "("
        depth -= ch_ == ")"
        cur += ch_
    if cur:
        terms.append(cur)
    acc = [[] for _ in range(nT)]
    for t in terms:
        m = re.search(r"(?:^|(?<=[*+-]))T(\d+)(?:\*|$)", t)
        if not m:
            raise RuntimeError(f"FORM output term without a tag: {t}")
        k = int(m.group(1))
        rest = (t[:m.start()] + t[m.end():]).strip("*")
        rest = re.sub(r"\*\*", "*", rest)
        if rest in ("", "+"):
            rest = "+1"
        elif rest == "-":
            rest = "-1"
        elif rest.endswith("*"):
            rest = rest[:-1]
        acc[k].append(rest if rest[0] in "+-" else "+" + rest)
    outs = [tr("(" + "".join(a_).lstrip("+") + ")") if a_ else "0" for a_ in acc]
    return lines, outs


# ---------------------------------------------------------------------------------------------
# C++ emission
# ---------------------------------------------------------------------------------------------

def body_cpp(lines, outs, indent="        ", static=False, out_names=None, tail=()):
    text = " ".join(rhs for _, rhs in lines) + " " + " ".join(outs)
    used = lambda nm: re.search(r"\b" + nm + r"\b", text) is not None
    pre = ([] if static else ["FP const a = hole.a;"]) + ["FP const Q = hole.Q;", "FP const rs = hole.rs;"]
    need_c = used("cs") or (not static and (used("Sg") or used("iSg")))
    need_s = used("sn") or used("isn")
    if need_s:
        pre.append("FP const sn = sin(x[2]);")
    if need_c:
        pre.append("FP const cs = cos(x[2]);")
    if used("Sg") or used("iSg"):
        pre.append("FP const Sg = x[1] * x[1];" if static else "FP const Sg = x[1] * x[1] + a * a * cs * cs;")
    if used("Dl") or used("iDl"):
        pre.append("FP const Dl = x[1] * x[1] - rs * x[1] + Q * Q;" if static else "FP const Dl = x[1] * x[1] - rs * x[1] + a * a + Q * Q;")
    if used("iSg"):
        pre.append("FP const iSg = FP(1) / Sg;")
    if used("iDl"):
        pre.append("FP const iDl = FP(1) / Dl;")
    if used("isn"):
        pre.append("FP const isn = FP(1) / sn;")
    if used("ir"):
        pre.append("FP const ir = FP(1) / x[1];")
    wnames = []
    for lhs, _ in lines:
        if lhs not in wnames:
            wnames.append(lhs)
    out = [indent + p for p in pre]
    if wnames:
        out.append(indent + "FP " + ", ".join(wnames) + ";")
    out += [f"{indent}{lhs} = {rhs};" for lhs, rhs in lines]
    out_names = out_names or [f"ch[{i}]" for i in range(len(outs))]
    out += [f"{indent}{nm} = {o};" for nm, o in zip(out_names, outs)]
    out += [f"{indent}{t}" for t in tail]
    return "\n".join(out)


def count_ops(lines, outs):
    text = " ".join(rhs for _, rhs in lines) + " " + " ".join(outs)
    text = re.sub(r"FP\([\d.]+/[\d.]+\)", "K", text)
    mul = text.count("*") + sum(int(n) - 1 for n in re.findall(r"pown\([^,()]+,\s*(\d+)\)", text))
    add = len(re.findall(r"(?<=[\w)\]])\s*[+-]\s*(?=[\w(])", text))
    div = text.count("/")
    return mul, add, div


def current_body():
    src = CUDA_RAY.read_text()
    i = src.index("inline void christoffel(")
    j = src.index("{", i)
    k = src.index("\n}\n", j)
    return src[j + 1:k].strip("\n")


# ---------------------------------------------------------------------------------------------
# Test states and 40-digit reference
# ---------------------------------------------------------------------------------------------

CONFIGS = [(0.0, 0.0), (0.012, 0.0), (0.024, 0.0), (0.02, 0.01), (0.0, 0.01)]   # (a, Q), rs = 0.05
RS = 0.05


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def make_states(n, seed=1):
    """Null rays at random points between the horizon and the escape sphere (rs = 0.05 scene)."""
    rnd = random.Random(seed)
    import math
    states = []
    for k in range(n):
        cfg = k % len(CONFIGS)
        av, Qv = CONFIGS[cfg]
        rp = (RS + math.sqrt(RS * RS - 4 * (av * av + Qv * Qv))) / 2
        rr = math.exp(rnd.uniform(math.log(rp + 0.001), math.log(1.01)))
        th = rnd.uniform(1e-3, 2e-2) if rnd.random() < 0.05 else rnd.uniform(0.02, math.pi - 0.02)
        if rnd.random() < 0.5 and th < 0.03:
            th = math.pi - th
        n3 = [rnd.gauss(0, 1) for _ in range(3)]
        nn = math.sqrt(sum(x * x for x in n3))
        n3 = [x / nn for x in n3]
        sn, cs = math.sin(th), math.cos(th)
        sd = math.sqrt(rr * rr - RS * rr + av * av + Qv * Qv)
        rho = math.sqrt(rr * rr + av * av * cs * cs)
        scale = rnd.uniform(0.5, 2.0)
        vv = [((rr * rr + av * av) / sd + n3[2] * av * sn) / rho, n3[0] * sd / rho, n3[1] / rho,
              (av / sd + n3[2] / sn) / rho]
        vv = [f32(scale * x) for x in vv]
        states.append((cfg, f32(av), f32(Qv), f32(RS), [0.0, f32(rr), f32(th), f32(rnd.uniform(0, 6.28))], vv))
    return states


def reference(states, chs_general):
    mpmath.mp.dps = 40
    fns = [sp.lambdify([r, s, c, a, Q, rs, S, Dl, *v], e, modules="mpmath") for e in chs_general]
    out = []
    for cfg, av, Qv, rsv, xx, vv in states:
        R, th = mpmath.mpf(xx[1]), mpmath.mpf(xx[2])
        A, QQ, RR = mpmath.mpf(av), mpmath.mpf(Qv), mpmath.mpf(rsv)
        sv, cv = mpmath.sin(th), mpmath.cos(th)
        Sv = R * R + A * A * cv * cv
        Dv = R * R - RR * R + A * A + QQ * QQ
        args = [R, sv, cv, A, QQ, RR, Sv, Dv] + [mpmath.mpf(x) for x in vv]
        out.append([float(f(*args)) for f in fns])
    return out


def ham_states(states):
    """The same states with v replaced by p_a = g_ab v^b (40 digits, then rounded to float32)."""
    mpmath.mp.dps = 40
    g = derive(a) and derive.g
    gf = {(i_, j_): sp.lambdify([r, s, c, a, Q, rs, S, Dl], g[i_, j_], modules="mpmath")
          for i_ in range(4) for j_ in range(4) if g[i_, j_] != 0}
    out = []
    for cfg, av, Qv, rsv, xx, vv in states:
        R, th = mpmath.mpf(xx[1]), mpmath.mpf(xx[2])
        A, QQ, RR = mpmath.mpf(av), mpmath.mpf(Qv), mpmath.mpf(rsv)
        sv, cv = mpmath.sin(th), mpmath.cos(th)
        args = [R, sv, cv, A, QQ, RR, R * R + A * A * cv * cv, R * R - RR * R + A * A + QQ * QQ]
        pp = [f32(float(sum(gf[(i_, j_)](*args) * mpmath.mpf(vv[j_]) for j_ in range(4) if (i_, j_) in gf)))
              for i_ in range(4)]
        out.append((cfg, av, Qv, rsv, xx, pp))
    return out


def ham_reference(hstates):
    """[kx0..3, kp0..3] at 40 digits (kp0 = kp3 = 0)."""
    mpmath.mp.dps = 40
    derive(a)
    fns = [sp.lambdify([r, s, c, a, Q, rs, S, Dl, *pm], e, modules="mpmath") for e in derive.H]
    out = []
    for cfg, av, Qv, rsv, xx, pp in hstates:
        R, th = mpmath.mpf(xx[1]), mpmath.mpf(xx[2])
        A, QQ, RR = mpmath.mpf(av), mpmath.mpf(Qv), mpmath.mpf(rsv)
        sv, cv = mpmath.sin(th), mpmath.cos(th)
        args = [R, sv, cv, A, QQ, RR, R * R + A * A * cv * cv, R * R - RR * R + A * A + QQ * QQ] + [mpmath.mpf(x) for x in pp]
        k_ = [float(f(*args)) for f in fns]
        out.append(k_[:4] + [0.0, k_[4], k_[5], 0.0])
    return out


def write_states(d, states, refs, prefix=""):
    d.mkdir(parents=True, exist_ok=True)
    with open(d / f"{prefix}states.bin", "wb") as fh:
        fh.write(struct.pack("<q", len(states)))
        for cfg, av, Qv, rsv, xx, vv in states:
            fh.write(struct.pack("<i11f", cfg, av, Qv, rsv, *xx, *vv))
    with open(d / f"{prefix}ref.bin", "wb") as fh:
        for rf in refs:
            fh.write(struct.pack(f"<{len(rf)}d", *rf))
    with open(d / "configs.txt", "w") as fh:
        for av, Qv in CONFIGS:
            fh.write(f"{av} {Qv} {RS}\n")


# ---------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------

FORM_LEVELS = {
    "O1": "O1",
    "O2": "O2",
    "O3": "O3",
    "O3e": "O3,mctsnumexpand=3000,mctsconstant=1.0",
    "O3c01": "O3,mctsnumexpand=3000,mctsconstant=0.1",
    "O3c5": "O3,mctsnumexpand=3000,mctsconstant=5.0",
    "O3g": "O3,method=greedy",
    "O3x": "O3,mctsnumexpand=10000,mctsconstant=1.0",
    "O3x03": "O3,mctsnumexpand=10000,mctsconstant=0.3",
}


LS = sp.symbols("L0 L1 L2 L3")


def build_variant(chs, a_, basis, trig, opt):
    """basis 'SD'/'SDx': optimize ch directly.  'LSD'/'LSDx': two stages, the first-kind
    contraction L_l (derive.L) optimized, then ch^i = -g^il L_l with the closed-form inverse."""
    two = basis.startswith("L")
    if two:
        derive(a_)
        chs = derive.L
        basis = basis[1:]
    ex = make_basis(chs, a_, basis, trig)
    if opt == "sympy":
        lines, outs = opt_sympy(ex)
    elif opt == "symengine":
        lines, outs = opt_sympy(ex, use_symengine=True)
    else:
        lines, outs = opt_form(ex, FORM_LEVELS[opt])
    if not two:
        return lines, outs
    gi = derive.gi
    lines = lines + [(f"L{i}", o) for i, o in enumerate(outs)]
    raise_ = [sp.expand(-sum(gi[i, l] * LS[l] for l in range(4) if gi[i, l] != 0)) for i in range(4)]
    raise_ = [laurent_to_atoms(reduce_trig(e, trig)) for e in raise_]
    l2, o2 = opt_sympy(raise_, prefix="u", extra={L_: L_ for L_ in LS})
    return lines + l2, o2


HAM_OUT = ["kx[0]", "kx[1]", "kx[2]", "kx[3]", "kp[1]", "kp[2]"]
HAM_TAIL = ("kp[0] = FP(0);   // p_t and p_phi are conserved", "kp[3] = FP(0);")


def optimize(ex, opt):
    if opt == "sympy":
        return opt_sympy(ex)
    if opt == "symengine":
        return opt_sympy(ex, use_symengine=True)
    return opt_form(ex, FORM_LEVELS[opt])


def build_ham_variant(a_, basis, trig, opt):
    """Hamiltonian right-hand side (kx[0..3], kp[1], kp[2]).  basis 'SD'/'SDx': all six outputs
    optimized together.  'GSD'/'GSDx': two stages, the inverse metric entries and their r and
    theta derivatives (derive.Hgi) optimized, then contracted with p."""
    derive(a_)
    if not basis.startswith("G"):
        return optimize(make_basis(derive.H, a_, basis, trig), opt)
    items = [(k_, e) for k_, e in derive.Hgi.items() if e != 0]
    lines, outs = optimize(make_basis([e for _, e in items], a_, basis[1:], trig), opt)
    lines = lines + [(k_, o) for (k_, _), o in zip(items, outs)]
    G = {k_: sp.Symbol(k_) for k_, _ in items}
    gg = lambda nm: G.get(nm, 0)
    GI = [(0, 0), (0, 3), (3, 3), (1, 1), (2, 2)]
    gfull = lambda i_, j_: gg(f"G{min(i_, j_)}{max(i_, j_)}")
    ex2 = [sp.expand(sum(gfull(i_, l_) * pm[l_] for l_ in range(4))) for i_ in range(4)]
    for kn in ("r", "q"):
        ex2.append(sp.expand(-sp.Rational(1, 2) * sum((1 if i_ == j_ else 2) * gg(f"dG{i_}{j_}{kn}") * pm[i_] * pm[j_]
                                                       for i_, j_ in GI)))
    l2, o2 = opt_sympy(ex2, prefix="u", extra=G)
    return lines + l2, o2


def install(name, ham=False):
    if ham:
        return install_ham(name)
    """Replace christoffel()'s body in cuda_ray.h with CH_<name>::eval from christoffel_variants.h."""
    hdr = OUT_H.read_text()
    i = hdr.index(f"struct CH_{name}\n")
    j = hdr.index("    {\n", hdr.index("static inline void eval(", i)) + len("    {\n")
    k = hdr.index("\n    }\n};", j)
    body = textwrap.dedent(hdr[j:k])
    body = textwrap.indent(body, "    ")
    src = CUDA_RAY.read_text()
    a_ = src.index("template <class FP>\ninline void christoffel(")
    b_ = src.index("{", src.index("inline void christoffel(", a_))
    e_ = src.index("\n}\n", b_)
    note = (f"// Generated: tools/gen_christoffel.py variant {name} (chosen by tests/bench_christoffel.cpp;\n"
            f"// regenerate with  gen_christoffel.py && make bench_christoffel && gen_christoffel.py --install NAME).\n")
    marker = "// Generated: tools/gen_christoffel.py variant"
    pre = src[:a_]
    if marker in pre[-400:]:
        pre = pre[:pre.rindex(marker)]
    src = pre + note + src[a_:b_ + 1] + "\n" + body + src[e_:]
    CUDA_RAY.write_text(src)
    print(f"installed {name} into {CUDA_RAY}", file=sys.stderr)


def install_ham(name):
    """Replace hamiltonian()'s body in cuda_ray.h with HM_<name>::eval from hamiltonian_variants.h."""
    hdr = OUT_HAM.read_text()
    i = hdr.index(f"struct HM_{name}\n")
    j = hdr.index("    {\n", hdr.index("static inline void eval(", i)) + len("    {\n")
    k = hdr.index("\n    }\n};", j)
    body = hdr[j:k]
    body = body.replace("        FP* const kx = out;\n        FP* const kp = out + D;\n", "", 1)
    body = textwrap.indent(textwrap.dedent(body), "    ")
    src = CUDA_RAY.read_text()
    a_ = src.index("template <class FP>\ninline void hamiltonian(")
    b_ = src.index("{", src.index("inline void hamiltonian(", a_))
    e_ = src.index("\n}\n", b_)
    note = (f"// Generated: tools/gen_christoffel.py --hamiltonian variant {name} (chosen by\n"
            f"// bench_hamiltonian; see tools/gen_christoffel.py).\n")
    marker = "// Generated: tools/gen_christoffel.py --hamiltonian variant"
    pre = src[:a_]
    if marker in pre[-400:]:
        pre = pre[:pre.rindex(marker)]
    src = pre + note + src[a_:b_ + 1] + "\n" + body + src[e_:]
    CUDA_RAY.write_text(src)
    print(f"installed {name} into hamiltonian() in {CUDA_RAY}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--states", default=None, help="write test states + reference to this directory")
    ap.add_argument("--nstates", type=int, default=20000)
    ap.add_argument("--quick", action="store_true", help="a small subset of variants")
    ap.add_argument("--only", default=None, help="comma-separated variant names")
    ap.add_argument("--emit", default=None, help="print one variant's C++ body and exit")
    ap.add_argument("--install", default=None, help="copy variant NAME from christoffel_variants.h into cuda_ray.h")
    ap.add_argument("--hamiltonian", action="store_true",
                    help="the Hamiltonian right-hand side hamiltonian() instead of christoffel(): variants to "
                         "tests/hamiltonian_variants.h, states to ham_states.bin / ham_ref.bin, --install into hamiltonian()")
    args = ap.parse_args()
    if args.install:
        install(args.install, ham=args.hamiltonian)
        return
    if args.hamiltonian:
        return main_ham(args)

    t0 = time.time()
    gen = derive(a)
    stat = derive(sp.Integer(0))
    print(f"derived in {time.time() - t0:.1f} s; terms per component: general "
          f"{[len(sp.Add.make_args(e)) for e in gen]}, a=0 {[len(sp.Add.make_args(e)) for e in stat]}",
          file=sys.stderr)

    if args.states:
        st = make_states(args.nstates)
        t1 = time.time()
        refs = reference(st, gen)
        write_states(Path(args.states), st, refs)
        print(f"{len(st)} states + reference in {time.time() - t1:.1f} s -> {args.states}", file=sys.stderr)

    bases = [(p + b, t) for p in ("L", "") for b in ("SD", "SDx") for t in ("none", "c2", "s2")]
    opts = ["sympy", "symengine", "O1", "O2", "O3", "O3e", "O3c01", "O3c5", "O3g", "O3x", "O3x03"]
    if args.quick:
        bases = [("LSD", "none"), ("LSDx", "none"), ("LSD", "c2")]
        opts = ["sympy", "O2", "O3"]
    plan = [(f"{b}_{t}_{o}", b, t, o) for b, t in bases for o in opts]
    if args.only or args.emit:
        want = set((args.only or args.emit).split(","))
        plan = [p for p in plan if p[0] in want or p[0].replace("_a0", "") in want]

    variants = []   # (name, general body, a0 body or None, ops)
    for name, b, t, o in plan:
        t1 = time.time()
        try:
            lg, og = build_variant(gen, a, b, t, o)
            l0, o0 = build_variant(stat, sp.Integer(0), b, t, o)
        except Exception as e:  # noqa: BLE001
            print(f"  {name}: FAILED {e}", file=sys.stderr)
            continue
        ops = count_ops(lg, og)
        ops0 = count_ops(l0, o0)
        print(f"  {name:22s} general mul/add/div {ops}  a=0 {ops0}  ({time.time() - t1:.1f} s)", file=sys.stderr)
        variants.append((name, body_cpp(lg, og), body_cpp(l0, o0, static=True), ops, ops0))

    if args.emit:
        for name, bg, b0, *_ in variants:
            print(bg)
        return

    # header
    cur = current_body()
    hdr = ["// Generated by tools/gen_christoffel.py: christoffel() variants for tests/bench_christoffel.cpp.",
           "// Each struct CH_<name> has eval(hole, x, v, ch) = dv/dlambda, like christoffel() in cuda_ray.h.",
           "// <name>_a0 variants call a separate a = 0 body when hole.a == 0 (uniform over the frame).",
           "#pragma once", '#include "../cuda_ray.h"', "",
           "struct CH_current", "{", "    static constexpr int NOUT = 4;", "    template <class FP>",
           "    static inline void eval(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
           "FP const* const __restrict__ v, FP* const __restrict__ ch)", "    {", cur, "    }", "};", ""]
    names = ["current"]
    table = ["//   current: the christoffel() in cuda_ray.h"]
    if variants:   # current + the a = 0 body with the fewest ops
        best0 = min(variants, key=lambda t: sum(t[4]))
        hdr += ["struct CH_current_a0", "{", "    static constexpr int NOUT = 4;", "    template <class FP>",
                "    static inline void eval(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
                "FP const* const __restrict__ v, FP* const __restrict__ ch)", "    {",
                "        if (hole.a == FP(0))", "        {", textwrap.indent(best0[2], "    "), "            return;", "        }",
                "        {", textwrap.indent(cur, "    "), "        }", "    }", "};", ""]
        names.append("current_a0")
        table.append(f"//   current_a0: current, plus the a = 0 body of {best0[0]}")
    for name, bg, b0, ops, ops0 in variants:
        for disp in ("", "_a0"):
            nm = name + disp
            names.append(nm)
            hdr += [f"struct CH_{nm}", "{", "    static constexpr int NOUT = 4;", "    template <class FP>",
                    "    static inline void eval(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
                    "FP const* const __restrict__ v, FP* const __restrict__ ch)", "    {"]
            if disp:
                hdr += ["        if (hole.a == FP(0))", "        {", textwrap.indent(b0, "    "), "            return;", "        }"]
            hdr += [bg, "    }", "};", ""]
        table.append(f"//   {name}: general mul/add/div {ops}, a=0 {ops0}")
    hdr += ["// Op counts (rough, from the C text):"] + table + [""]
    hdr += ["#define BENCH_VARIANTS(X) \\"] + [f"    X(CH_{nm}) \\" for nm in names] + [""]
    OUT_H.write_text("\n".join(hdr))
    print(f"{len(names)} variants -> {OUT_H}", file=sys.stderr)


def main_ham(args):
    t0 = time.time()
    derive(a)
    gen = derive.H
    derive(sp.Integer(0))
    stat = derive.H
    print(f"derived in {time.time() - t0:.1f} s; terms per output (kx0..3, kp_r, kp_theta): general "
          f"{[len(sp.Add.make_args(e)) for e in gen]}, a=0 {[len(sp.Add.make_args(e)) for e in stat]}",
          file=sys.stderr)
    if args.states:
        st = ham_states(make_states(args.nstates))
        t1 = time.time()
        write_states(Path(args.states), st, ham_reference(st), prefix="ham_")
        print(f"{len(st)} Hamiltonian states + reference in {time.time() - t1:.1f} s -> {args.states}", file=sys.stderr)

    bases = [(p_ + b, t) for p_ in ("G", "") for b in ("SD", "SDx") for t in ("none", "c2", "s2")]
    opts = ["sympy", "symengine", "O1", "O2", "O3", "O3e", "O3c01", "O3c5", "O3g", "O3x", "O3x03"]
    if args.quick:
        bases = [("GSD", "c2"), ("SD", "c2")]
        opts = ["sympy", "O3", "O3e"]
    plan = [(f"H_{b}_{t}_{o}", b, t, o) for b, t in bases for o in opts]
    if args.only:
        want = set(args.only.split(","))
        plan = [p_ for p_ in plan if p_[0] in want]

    hdr = ["// Generated by tools/gen_christoffel.py --hamiltonian: hamiltonian() variants for",
           "// bench_hamiltonian (tests/bench_christoffel.cpp built with -DVARIANTS_H=hamiltonian_variants.h).",
           "// Each struct HM_<name> has eval(hole, x, p, out): out[0..3] = dx/dlambda = g^-1 p,",
           "// out[4..7] = dp/dlambda = -1/2 dg^-1/dx p p.  <name>_a0: separate a = 0 body.",
           "#pragma once", '#include "../cuda_ray.h"', ""]
    names = []
    sig = ("    static inline void eval(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
           "FP const* const __restrict__ p, FP* const __restrict__ out)")
    for name, b, t, o in plan:
        t1 = time.time()
        try:
            lg, og = build_ham_variant(a, b, t, o)
            l0, o0 = build_ham_variant(sp.Integer(0), b, t, o)
        except Exception as e:  # noqa: BLE001
            print(f"  {name}: FAILED {e}", file=sys.stderr)
            continue
        ops, ops0 = count_ops(lg, og), count_ops(l0, o0)
        print(f"  {name:24s} general mul/add/div {ops}  a=0 {ops0}  ({time.time() - t1:.1f} s)", file=sys.stderr)
        bg = body_cpp(lg, og, out_names=HAM_OUT, tail=HAM_TAIL)
        b0 = body_cpp(l0, o0, static=True, out_names=HAM_OUT, tail=HAM_TAIL)
        for disp in ("", "_a0"):
            nm = name + disp
            names.append(nm)
            hdr += [f"struct HM_{nm}", "{", "    static constexpr int NOUT = 8;", "    template <class FP>", sig, "    {",
                    "        FP* const kx = out;", "        FP* const kp = out + D;"]
            if disp:
                hdr += ["        if (hole.a == FP(0))", "        {", textwrap.indent(b0, "    "), "            return;", "        }"]
            hdr += [bg, "    }", "};", ""]
    hdr += ["#define BENCH_VARIANTS(X) \\"] + [f"    X(HM_{nm}) \\" for nm in names] + [""]
    OUT_HAM.write_text("\n".join(hdr))
    print(f"{len(names)} variants -> {OUT_HAM}", file=sys.stderr)


if __name__ == "__main__":
    main()
