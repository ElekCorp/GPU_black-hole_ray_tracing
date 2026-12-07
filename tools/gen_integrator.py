#!/usr/bin/env python3
"""Generate optimized C++ Runge-Kutta step functions from nodepy methods.

The generated functions are the integrators of OpenACC_cli/cuda_ray.h; they integrate the geodesic system

    x' = v,   v' = christoffel(hole, x, v)

for one step of size `de`, updating x and v in place:

    template <class FP>
    inline void NAME(kerr_black_hole<FP> const& hole,
                     FP* const __restrict__ x, FP* const __restrict__ v, FP& de);

Optimizations over hand-written Runge-Kutta code:
  * exact rational coefficients from nodepy, emitted as correctly rounded
    literals (the exact fraction is kept in a comment),
  * zero coefficients are dropped and unit coefficients are not multiplied,
  * `de` is factored out of every stage sum (one multiply per component),
  * christoffel() writes straight into the stage buffers (no copy loops),
  * kx_j == stage velocity, so no separate kx arrays exist; the stage-0
    velocity is `v` itself,
  * stage buffers are kept only while a later stage or the final update
    reads them; the rest share one scratch buffer,
  * stages that nothing reads (e.g. the FSAL stage of DP5/Tsit5/BS3 when the
    main weights are used) are removed, saving a christoffel() call.

Usage from the command line:

    python tools/gen_integrator.py --list
    python tools/gen_integrator.py --all -o OpenACC_cli/rk_generated.h   # every method (+ _emb variants)
    python tools/gen_integrator.py DP5 Tsit5 RK44 -o OpenACC_cli/rk_generated.h
    python tools/gen_integrator.py DP5 --embedded --name RK6     # DP5's 4th-order weights (the old RK6)
    python tools/gen_integrator.py DP5 PD8 --selftest            # compile + measure the order

Usage from Python / a notebook (any explicit nodepy method works):

    from nodepy import rk
    import gen_integrator as gi
    print(gi.generate_function(rk.loadRKM('Tsit5')))
    print(gi.generate_header([rk.extrap(6), rk.loadRKM('BS5')]))
"""

from __future__ import annotations

import argparse
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unicodedata
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import sympy
from nodepy import rk

REPO_ROOT = Path(__file__).resolve().parent.parent
OPENACC_DIR = REPO_ROOT / "OpenACC_cli"


# --------------------------------------------------------------------------
# Coefficient handling
# --------------------------------------------------------------------------

def _to_exact(c) -> sympy.Expr:
    """Turn a nodepy coefficient (sympy number, Fraction, int or float) into a sympy number."""
    if isinstance(c, sympy.Basic):
        return sympy.nsimplify(c) if c.is_Float else c
    if isinstance(c, (int, Fraction)):
        return sympy.Rational(c)
    f = float(c)
    # Floats: recover a short rational if one reproduces the value exactly.
    fr = Fraction(f).limit_denominator(10**12)
    if float(fr) == f:
        return sympy.Rational(fr.numerator, fr.denominator)
    return sympy.Float(f, 17)


def _literal(c: sympy.Expr) -> str:
    """Correctly rounded double literal for a positive coefficient."""
    if c.is_Integer:
        return f"{int(c)}.0"
    val = sympy.N(c, 30)
    s = repr(float(val))  # shortest round-trip repr of the nearest double
    if "e" not in s and "." not in s:
        s += ".0"
    return s


def _comment(c: sympy.Expr) -> str:
    if c.is_Rational and not c.is_Integer:
        return f"{c.p}/{c.q}"
    if c.is_Integer:
        return ""
    return str(sympy.nsimplify(c))


@dataclass
class _Term:
    coef: sympy.Expr  # never zero
    ref: str          # C++ array expression, indexed with [i]


def _linear_combination(terms: list[_Term], consts: dict[sympy.Expr, str]) -> str:
    """'c1*a[i] - c2*b[i] + c[i]' with constants hoisted into `consts`."""
    out = []
    for n, t in enumerate(terms):
        neg = t.coef < 0
        mag = -t.coef if neg else t.coef
        if mag == 1:
            body = f"{t.ref}[i]"
        else:
            if mag not in consts:
                consts[mag] = f"c{len(consts)}"
            body = f"{consts[mag]} * {t.ref}[i]"
        if n == 0:
            out.append(f"-{body}" if neg else body)
        else:
            out.append(f"- {body}" if neg else f"+ {body}")
    return " ".join(out)


# --------------------------------------------------------------------------
# Code generation
# --------------------------------------------------------------------------

def _sanitize(name: str) -> str:
    name = unicodedata.normalize("NFKD", name).encode("ascii", "ignore").decode()
    name = re.sub(r"\W+", "_", name).strip("_")
    if not name or name[0].isdigit():
        name = "M_" + name
    return name


def method_label(method) -> str:
    return getattr(method, "shortname", None) or getattr(method, "name", None) or "RK"


def _weights(method, embedded: bool):
    if embedded:
        if not hasattr(method, "bhat"):
            raise ValueError(f"{method_label(method)} has no embedded weights (bhat)")
        return method.bhat
    return method.b


def method_order(method, embedded: bool = False) -> int:
    if embedded:
        return method.embedded_method.order()
    return method.order()


def generate_function(method, name: str | None = None, embedded: bool = False) -> str:
    """Return the C++ source of one templated step function for `method`."""
    A = [[_to_exact(a) for a in row] for row in method.A]
    b = [_to_exact(x) for x in _weights(method, embedded)]
    s = len(b)

    for i in range(s):
        for j in range(i, s):
            if A[i][j] != 0:
                raise ValueError(
                    f"{method_label(method)} is not explicit (A[{i}][{j}] = {A[i][j]}); "
                    "only explicit Runge-Kutta methods can be generated")

    label = method_label(method)
    name = _sanitize(name) if name else default_name(method, embedded)
    order = method_order(method, embedded)

    # ---- liveness: which stages does anything read? --------------------
    live = [False] * s
    for j in range(s - 1, -1, -1):
        live[j] = b[j] != 0 or any(live[k] and A[k][j] != 0 for k in range(j + 1, s))
    # last stage index (among live stages) that reads stage j
    last_reader = [-1] * s
    for j in range(s):
        for k in range(j + 1, s):
            if live[k] and A[k][j] != 0:
                last_reader[j] = k
    live_stages = [j for j in range(s) if live[j]]
    n_eval = len(live_stages)

    consts: dict[sympy.Expr, str] = {}
    body: list[str] = []

    # stage j > 0 needs its own velocity buffer only if read after it is built
    # (kx_j = v_j).  Stage 0's velocity is the input v.
    def vref(j):
        return "v" if j == 0 else f"vs{j}"

    for j in live_stages:
        needs_own_v = j > 0 and (b[j] != 0 or last_reader[j] > j)
        if j == 0:
            xin, vin = "x", "v"
        else:
            x_terms = [_Term(A[j][k], vref(k)) for k in range(j) if A[j][k] != 0 and live[k]]
            v_terms = [_Term(A[j][k], f"kv{k}") for k in range(j) if A[j][k] != 0 and live[k]]
            vname = vref(j) if needs_own_v else "vtmp"
            decl_v = f"FP {vname}[D];" if needs_own_v else ""
            body.append(f"    // stage {j + 1}")
            if decl_v:
                body.append(f"    {decl_v}")
            body.append("    for (int i = 0; i < D; ++i)")
            body.append("    {")
            if x_terms:
                body.append(f"        xtmp[i] = x[i] + de * ({_linear_combination(x_terms, consts)});")
            else:
                body.append("        xtmp[i] = x[i];")
            if v_terms:
                body.append(f"        {vname}[i] = v[i] + de * ({_linear_combination(v_terms, consts)});")
            else:
                body.append(f"        {vname}[i] = v[i];")
            body.append("    }")
            xin, vin = "xtmp", vname
        body.append(f"    FP kv{j}[D];")
        body.append(f"    christoffel(hole, {xin}, {vin}, kv{j});")
        body.append("")

    # ---- final update ----------------------------------------------------
    x_terms = [_Term(b[j], vref(j)) for j in range(s) if b[j] != 0]
    v_terms = [_Term(b[j], f"kv{j}") for j in range(s) if b[j] != 0]
    body.append("    // update (x before v: x reads v[i] as the stage-1 velocity)")
    body.append("    for (int i = 0; i < D; ++i)")
    body.append("    {")
    body.append(f"        x[i] += de * ({_linear_combination(x_terms, consts)});")
    body.append(f"        v[i] += de * ({_linear_combination(v_terms, consts)});")
    body.append("    }")

    needs_tmp = any(j > 0 for j in live_stages)
    needs_vtmp = any("vtmp" in line for line in body)
    head = []
    for c, cname in consts.items():
        cm = _comment(c)
        head.append(f"    constexpr FP {cname} = FP({_literal(c)});" + (f"  // {cm}" if cm else ""))
    if head:
        head.append("")
    scratch = []
    if needs_tmp:
        scratch.append("    FP xtmp[D];")
    if needs_vtmp:
        scratch.append("    FP vtmp[D];")
    if scratch:
        scratch.append("")

    dropped = s - n_eval
    doc = [
        f"// {getattr(method, 'name', label)}"
        f"{' -- embedded weights' if embedded else ''}",
        f"// order {order}, {s} stages, {n_eval} christoffel() evaluations per step"
        + (f" ({dropped} unused stage{'s' if dropped > 1 else ''} removed)" if dropped else ""),
        f"// generated by tools/gen_integrator.py from nodepy -- do not edit by hand",
    ]
    return "\n".join(
        doc
        + ["template <class FP>",
           f"inline void {name}(kerr_black_hole<FP> const& hole, FP* const __restrict__ x, "
           "FP* const __restrict__ v, FP& de)",
           "{"]
        + head + scratch + body
        + ["}"]
    ) + "\n"


def generate_adaptive_function(method, name: str | None = None) -> str:
    """C++ source of one error-controlled step attempt for an embedded pair (method.bhat).

    The function does not change x or v.  It takes kv0 = christoffel(x, v), the first stage,
    which the caller keeps from the previous step, and writes

        xn, vn   the new state, with the main weights b (order p)
        kvn      christoffel(xn, vn), the next step's first stage; for FSAL methods this is
                 the last stage, otherwise it is evaluated only when the step is accepted

    and returns step_error() (cuda_ray.h) of the difference between the b and bhat solutions:
    the step is accepted when the result is not > 1.
    """
    A = [[_to_exact(a) for a in row] for row in method.A]
    b = [_to_exact(x) for x in method.b]
    bh = [_to_exact(x) for x in method.bhat]
    s = len(b)
    d = [b[j] - bh[j] for j in range(s)]
    label = method_label(method)
    name = _sanitize(name) if name else _sanitize(f"RK_{label}_adaptive")

    # FSAL: the last stage is evaluated at the new point itself (and only bhat uses it)
    fsal = s > 1 and b[-1] == 0 and all(A[-1][j] == b[j] for j in range(s - 1))

    live = [False] * s
    for j in range(s - 1, -1, -1):
        live[j] = b[j] != 0 or bh[j] != 0 or any(live[k] and A[k][j] != 0 for k in range(j + 1, s))
    last_reader = [-1] * s
    for j in range(s):
        for k in range(j + 1, s):
            if live[k] and A[k][j] != 0:
                last_reader[j] = k
    live_stages = [j for j in range(s) if live[j]]
    last = s - 1

    def vref(j):
        if j == 0:
            return "v"
        return "vn" if (fsal and j == last) else f"vs{j}"

    def kref(j):
        return "kvn" if (fsal and j == last) else f"kv{j}"

    consts: dict[sympy.Expr, str] = {}
    body: list[str] = []
    for j in live_stages:
        if j == 0 or (fsal and j == last):
            continue
        needs_own_v = b[j] != 0 or bh[j] != 0 or last_reader[j] > j
        x_terms = [_Term(A[j][k], vref(k)) for k in range(j) if A[j][k] != 0 and live[k]]
        v_terms = [_Term(A[j][k], kref(k)) for k in range(j) if A[j][k] != 0 and live[k]]
        vname = vref(j) if needs_own_v else "vtmp"
        body.append(f"    // stage {j + 1}")
        if needs_own_v:
            body.append(f"    FP {vname}[D];")
        body.append("    for (int i = 0; i < D; ++i)")
        body.append("    {")
        body.append(f"        xtmp[i] = x[i] + de * ({_linear_combination(x_terms, consts)});" if x_terms
                    else "        xtmp[i] = x[i];")
        body.append(f"        {vname}[i] = v[i] + de * ({_linear_combination(v_terms, consts)});" if v_terms
                    else f"        {vname}[i] = v[i];")
        body.append("    }")
        body.append(f"    FP {kref(j)}[D];")
        body.append(f"    christoffel(hole, xtmp, {vname}, {kref(j)});")
        body.append("")

    xb = [_Term(b[j], vref(j)) for j in range(s) if b[j] != 0]
    vb = [_Term(b[j], kref(j)) for j in range(s) if b[j] != 0]
    body.append("    // new state (main weights)")
    body.append("    for (int i = 0; i < D; ++i)")
    body.append("    {")
    body.append(f"        xn[i] = x[i] + de * ({_linear_combination(xb, consts)});")
    body.append(f"        vn[i] = v[i] + de * ({_linear_combination(vb, consts)});")
    body.append("    }")
    if fsal:
        body.append(f"    christoffel(hole, xn, vn, kvn);   // stage {s} (FSAL)")
    body.append("")
    xd = [_Term(d[j], vref(j)) for j in range(s) if d[j] != 0]
    vd = [_Term(d[j], kref(j)) for j in range(s) if d[j] != 0]
    body.append("    // error estimate: main minus embedded solution")
    body.append("    FP ex[D];")
    body.append("    FP ev[D];")
    body.append("    for (int i = 0; i < D; ++i)")
    body.append("    {")
    body.append(f"        ex[i] = de * ({_linear_combination(xd, consts)});")
    body.append(f"        ev[i] = de * ({_linear_combination(vd, consts)});")
    body.append("    }")
    body.append("    FP const err = step_error(hole, x, v, xn, vn, ex, ev);")
    if not fsal:
        body.append("    if (!(err > 1))")
        body.append("    {")
        body.append("        christoffel(hole, xn, vn, kvn);")
        body.append("    }")
    body.append("    return err;")

    head = []
    for c, cname in consts.items():
        cm = _comment(c)
        head.append(f"    constexpr FP {cname} = FP({_literal(c)});" + (f"  // {cm}" if cm else ""))
    if head:
        head.append("")
    scratch = []
    if any("xtmp" in line for line in body):
        scratch.append("    FP xtmp[D];")
    if any("vtmp" in line for line in body):
        scratch.append("    FP vtmp[D];")
    if scratch:
        scratch.append("")

    n_eval = len([j for j in live_stages if j > 0]) + (0 if fsal else 1)
    doc = [
        f"// {getattr(method, 'name', label)} -- error-controlled step attempt",
        f"// order {method.order()}, error estimate order {method.embedded_method.order()}, "
        f"{n_eval} christoffel() evaluations per accepted step"
        + (" (FSAL)" if fsal else "") + "; see RK_ADAPTIVE_INTEGRATOR in cuda_ray.h",
        "// generated by tools/gen_integrator.py from nodepy -- do not edit by hand",
    ]
    sig = ("inline FP {name}(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
           "FP const* const __restrict__ v, FP const* const __restrict__ kv0, FP const de, "
           "FP* const __restrict__ xn, FP* const __restrict__ vn, FP* const __restrict__ kvn)").format(name=name)
    return "\n".join(doc + ["template <class FP>", sig, "{"] + head + scratch + body + ["}"]) + "\n"


def generate_adaptive_ham_function(method, name: str | None = None) -> str:
    """Like generate_adaptive_function, for the first-order Hamiltonian system

        x' = kx(x, p),   p' = kp(x, p),   hamiltonian(hole, x, p, kx, kp)   (cuda_ray.h)

    with p the covariant momentum.  Here x' is not a state variable, so every stage keeps both
    halves of its derivative: k arrays hold 2*D values, kx = k[0..D), kp = k[D..2D).  k0 (in) and
    kn (out) are the derivative at the old and the new point, as kv0 and kvn are for the
    christoffel() form.  Returns step_error() of the (x, p) error estimate.
    """
    A = [[_to_exact(a) for a in row] for row in method.A]
    b = [_to_exact(x) for x in method.b]
    bh = [_to_exact(x) for x in method.bhat]
    s = len(b)
    d = [b[j] - bh[j] for j in range(s)]
    label = method_label(method)
    name = _sanitize(name) if name else _sanitize(f"RK_{label}_adaptive_ham")

    fsal = s > 1 and b[-1] == 0 and all(A[-1][j] == b[j] for j in range(s - 1))
    live = [False] * s
    for j in range(s - 1, -1, -1):
        live[j] = b[j] != 0 or bh[j] != 0 or any(live[k] and A[k][j] != 0 for k in range(j + 1, s))
    live_stages = [j for j in range(s) if live[j]]
    last = s - 1

    def kx(j):
        return "knx" if (fsal and j == last) else f"k{j}x"

    def kp(j):
        return "knp" if (fsal and j == last) else f"k{j}p"

    consts: dict[sympy.Expr, str] = {}
    body: list[str] = [
        "    FP const* const k0x = k0;",
        "    FP const* const k0p = k0 + D;",
        "    FP* const knx = kn;",
        "    FP* const knp = kn + D;",
        "",
    ]
    for j in live_stages:
        if j == 0 or (fsal and j == last):
            continue
        x_terms = [_Term(A[j][k], kx(k)) for k in range(j) if A[j][k] != 0 and live[k]]
        p_terms = [_Term(A[j][k], kp(k)) for k in range(j) if A[j][k] != 0 and live[k]]
        body.append(f"    // stage {j + 1}")
        body.append("    for (int i = 0; i < D; ++i)")
        body.append("    {")
        body.append(f"        xtmp[i] = x[i] + de * ({_linear_combination(x_terms, consts)});" if x_terms
                    else "        xtmp[i] = x[i];")
        body.append(f"        ptmp[i] = p[i] + de * ({_linear_combination(p_terms, consts)});" if p_terms
                    else "        ptmp[i] = p[i];")
        body.append("    }")
        body.append(f"    FP {kx(j)}[D], {kp(j)}[D];")
        body.append(f"    hamiltonian(hole, xtmp, ptmp, {kx(j)}, {kp(j)});")
        body.append("")

    xb = [_Term(b[j], kx(j)) for j in range(s) if b[j] != 0]
    pb = [_Term(b[j], kp(j)) for j in range(s) if b[j] != 0]
    body.append("    // new state (main weights)")
    body.append("    for (int i = 0; i < D; ++i)")
    body.append("    {")
    body.append(f"        xn[i] = x[i] + de * ({_linear_combination(xb, consts)});")
    body.append(f"        pn[i] = p[i] + de * ({_linear_combination(pb, consts)});")
    body.append("    }")
    if fsal:
        body.append(f"    hamiltonian(hole, xn, pn, knx, knp);   // stage {s} (FSAL)")
    body.append("")
    xd = [_Term(d[j], kx(j)) for j in range(s) if d[j] != 0]
    pd = [_Term(d[j], kp(j)) for j in range(s) if d[j] != 0]
    body.append("    // error estimate: main minus embedded solution")
    body.append("    FP ex[D];")
    body.append("    FP ep[D];")
    body.append("    for (int i = 0; i < D; ++i)")
    body.append("    {")
    body.append(f"        ex[i] = de * ({_linear_combination(xd, consts)});")
    body.append(f"        ep[i] = de * ({_linear_combination(pd, consts)});")
    body.append("    }")
    body.append("    FP const err = step_error(hole, x, p, xn, pn, ex, ep);")
    if not fsal:
        body.append("    if (!(err > 1))")
        body.append("    {")
        body.append("        hamiltonian(hole, xn, pn, knx, knp);")
        body.append("    }")
    body.append("    return err;")

    head = []
    for c, cname in consts.items():
        cm = _comment(c)
        head.append(f"    constexpr FP {cname} = FP({_literal(c)});" + (f"  // {cm}" if cm else ""))
    if head:
        head.append("")
    scratch = ["    FP xtmp[D];", "    FP ptmp[D];", ""] if any("xtmp" in line for line in body) else []

    n_eval = len([j for j in live_stages if j > 0]) + (0 if fsal else 1)
    doc = [
        f"// {getattr(method, 'name', label)} -- error-controlled step attempt, Hamiltonian form",
        f"// order {method.order()}, error estimate order {method.embedded_method.order()}, "
        f"{n_eval} hamiltonian() evaluations per accepted step"
        + (" (FSAL)" if fsal else "") + "; see RK_HAMILTONIAN_INTEGRATOR in cuda_ray.h",
        "// generated by tools/gen_integrator.py from nodepy -- do not edit by hand",
    ]
    sig = ("inline FP {name}(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
           "FP const* const __restrict__ p, FP const* const __restrict__ k0, FP const de, "
           "FP* const __restrict__ xn, FP* const __restrict__ pn, FP* const __restrict__ kn)").format(name=name)
    return "\n".join(doc + ["template <class FP>", sig, "{"] + head + scratch + body + ["}"]) + "\n"


def default_name(method, embedded: bool = False) -> str:
    return _sanitize(f"RK_{method_label(method)}{'_emb' if embedded else ''}")


def unique_names(methods, names, embedded) -> list[str]:
    """Fill in default names and make them unique (RK_X, RK_X_2, ...)."""
    names = list(names or [None] * len(methods))
    out, seen = [], set()
    for m, n, e in zip(methods, names, embedded):
        base = _sanitize(n) if n else default_name(m, e)
        cand, k = base, 2
        while cand in seen:
            cand, k = f"{base}_{k}", k + 1
        seen.add(cand)
        out.append(cand)
    return out


def generate_header(methods, names=None, embedded=False, guard="RK_GENERATED_H") -> str:
    """Header with one step function per method.  `methods` are nodepy RK objects."""
    emb = embedded if isinstance(embedded, (list, tuple)) else [embedded] * len(methods)
    names = unique_names(methods, names, emb)
    funcs = [generate_function(m, n, e) for m, n, e in zip(methods, names, emb)]
    # an error-controlled variant of every method that has embedded weights
    adaptive = [(m, f"{n}_adaptive") for m, n, e in zip(methods, names, emb) if not e and hasattr(m, "bhat")]
    afuncs = [generate_adaptive_function(m, n) for m, n in adaptive]
    hfuncs = [generate_adaptive_ham_function(m, f"{n}_ham") for m, n in adaptive]
    return "\n".join([
        f"#ifndef {guard}",
        f"#define {guard}",
        "",
        "// Runge-Kutta step functions generated by tools/gen_integrator.py (nodepy).",
        "// Include after black_hole.h; christoffel() and hamiltonian() are the ones from cuda_ray.h.",
        "",
        '#include "black_hole.h"',
        "",
        "template <class FP>",
        "inline void christoffel(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
        "FP const* const __restrict__ v, FP* const __restrict__ ch);",
        "",
        "\n".join(funcs),
        "// X-macro over every fixed-step function above: #define X(f) ... then RK_GENERATED_METHODS(X)",
        "#define RK_GENERATED_METHODS(X) \\",
        "\n".join(f"    X({n}) \\" for n in names),
        "",
        "",
        "// ---- error-controlled step attempts (embedded pairs) ----",
        "",
        "template <class FP>",
        "inline FP step_error(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
        "FP const* const __restrict__ v, FP const* const __restrict__ xn, FP const* const __restrict__ vn, "
        "FP const* const __restrict__ ex, FP const* const __restrict__ ev);",
        "",
        "\n".join(afuncs),
        "// X-macro over the error-controlled functions: X(f, q) with q the order of the error estimate",
        "#define RK_ADAPTIVE_METHODS(X) \\",
        "\n".join(f"    X({n}, {m.embedded_method.order()}) \\" for m, n in adaptive),
        "",
        "",
        "// ---- the same pairs for the Hamiltonian form: state (x, p), hamiltonian() from cuda_ray.h ----",
        "",
        "template <class FP>",
        "inline void hamiltonian(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, "
        "FP const* const __restrict__ p, FP* const __restrict__ kx, FP* const __restrict__ kp);",
        "",
        "\n".join(hfuncs),
        "// X-macro over the Hamiltonian-form functions: X(f, q) as for RK_ADAPTIVE_METHODS",
        "#define RK_HAMILTONIAN_METHODS(X) \\",
        "\n".join(f"    X({n}_ham, {m.embedded_method.order()}) \\" for m, n in adaptive),
        "",
        "",
        f"#endif // {guard}",
        "",
    ])


# --------------------------------------------------------------------------
# Self-test: compile the header and measure the convergence order
# --------------------------------------------------------------------------

_HARNESS = r"""
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "black_hole.h"

template <class FP>
static kerr_black_hole<FP> dummy_hole()
{
    FP const z[D] = {0, 0, 0, 0};
    return kerr_black_hole<FP>(1, 1, z, z, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
}

// Nonlinear test field (not the Kerr one, so the exact order is visible):
// anharmonic, velocity-coupled oscillator on all D components.
template <class FP>
inline void christoffel(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x,
                        FP const* const __restrict__ v, FP* const __restrict__ ch)
{
    FP r2 = 1;
    for (int i = 0; i < D; ++i) r2 += x[i] * x[i];
    for (int i = 0; i < D; ++i)
        ch[i] = -x[i] / std::sqrt(r2) - FP(0.1) * v[i] * v[(i + 1) % D] + FP(0.05) * x[(i + 2) % D];
}

#include "rk_generated.h"

template <void (*STEP)(kerr_black_hole<double> const&, double*, double*, double&)>
static void run(char const* name, int nsteps_list_n, int const* nsteps_list)
{
    kerr_black_hole<double> const hole = dummy_hole<double>();
    for (int n = 0; n < nsteps_list_n; ++n)
    {
        int N = nsteps_list[n];
        double x[D] = {0.3, -0.2, 0.5, 0.1};
        double v[D] = {0.0, 0.4, -0.1, 0.2};
        double de = 6.0 / N;
        for (int k = 0; k < N; ++k) STEP(hole, x, v, de);
        std::printf("%s %d", name, N);
        for (int i = 0; i < D; ++i) std::printf(" %.17g", x[i]);
        for (int i = 0; i < D; ++i) std::printf(" %.17g", v[i]);
        std::printf("\n");
    }
}
"""


def _find_cxx(cxx: str | None) -> str:
    for c in [cxx, os.environ.get("CXX"), "g++", "c++", "clang++", "nvc++"]:
        if c and shutil.which(c):
            return c
    raise RuntimeError("no C++ compiler found (set --cxx or $CXX)")


def selftest(methods, names, embedded, cxx=None) -> bool:
    cxx = _find_cxx(cxx)
    fnames = unique_names(methods, names, embedded)
    header = generate_header(methods, fnames, embedded)
    orders = [method_order(m, e) for m, e in zip(methods, embedded)]
    steps = [6, 12, 24, 48, 96, 192, 384, 768]

    main = ["int main()", "{", f"    int const ns[] = {{{', '.join(map(str, steps))}}};"]
    for f in fnames:
        main.append(f'    run<{f}<double>>("{f}", {len(steps)}, ns);')
        main.append(f"    {{ auto const h = dummy_hole<float>(); float x[D]{{}}, v[D]{{}}, de = 0.01f; "
                    f"{f}<float>(h, x, v, de); }}")
    main.append("    return 0;\n}")

    ok = True
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        (td / "rk_generated.h").write_text(header)
        (td / "test.cpp").write_text(_HARNESS + "\n".join(main) + "\n")
        exe = td / "test"
        cmd = [cxx, "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", "-Wno-unused-parameter",
               f"-I{OPENACC_DIR}", f"-I{td}", str(td / "test.cpp"), "-o", str(exe)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stderr, file=sys.stderr)
            print("FAIL: generated code does not compile", file=sys.stderr)
            return False
        print(f"compiled cleanly with {cxx} -Wall -Wextra -Werror (double and float)")

        out = subprocess.run([str(exe)], capture_output=True, text=True, check=True).stdout
        res: dict[str, list[tuple[int, list[float]]]] = {}
        for line in out.strip().splitlines():
            parts = line.split()
            res.setdefault(parts[0], []).append((int(parts[1]), [float(p) for p in parts[2:]]))

        for f, p in zip(fnames, orders):
            sols = res[f]
            # Richardson-style estimate: e(N) = |y_N - y_2N|, p ~ log2(e(N)/e(2N))
            errs = [max(abs(a - b) for a, b in zip(sols[k][1], sols[k + 1][1]))
                    for k in range(len(sols) - 1)]
            ests = [math.log2(errs[k] / errs[k + 1])
                    for k in range(len(errs) - 1)
                    if errs[k + 1] > 1e-11 and errs[k] > 0]
            if not ests:
                print(f"  {f:<24s} nominal order {p}, NOT MEASURED: already at double round-off "
                      f"for {steps[1]} steps (coarsest diff {errs[0]:.1e})")
                continue
            # use the finest pair still well above round-off
            est = ests[-1]
            good = est > p - 0.5
            ok &= good
            print(f"  {f:<24s} nominal order {p}, measured {est:5.2f}  "
                  f"{'OK' if good else 'FAIL'}   (estimates: {', '.join(f'{e:.2f}' for e in ests)})")

        # Also make sure the header drops into the real code base.
        real = OPENACC_DIR / "cuda_ray.h"
        if real.exists():
            src = td / "real.cpp"
            src.write_text('#include <cstdint>\n#include "cuda_ray.h"\n#include "rk_generated.h"\n'
                           "template void " + fnames[0] +
                           "<double>(kerr_black_hole<double> const&, double*, double*, double&);\n")
            r = subprocess.run([cxx, "-std=c++17", "-fsyntax-only", f"-I{OPENACC_DIR}", f"-I{td}",
                                str(src)], capture_output=True, text=True)
            if r.returncode == 0:
                print("  header also compiles together with OpenACC_cli/cuda_ray.h")
            else:
                print("  note: could not compile alongside cuda_ray.h with this compiler:\n"
                      + "\n".join(r.stderr.splitlines()[:8]))
    return ok


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def all_methods():
    """Every explicit nodepy method, plus its embedded-weights variant (`_emb`) when it has one."""
    allm = rk.loadRKM("All")
    methods, names, embedded, seen = [], [], [], set()
    for k in sorted(allm):
        m = allm[k]
        key = _sanitize(k)          # "Söderlind43" and "Soderlind43" are the same method
        if not m.is_explicit() or key in seen:
            continue
        seen.add(key)
        for emb in ([False, True] if hasattr(m, "bhat") else [False]):
            methods.append(m)
            names.append(f"RK_{key}{'_emb' if emb else ''}")
            embedded.append(emb)
    return methods, names, embedded


def load_method(spec: str):
    """'DP5' -> nodepy loadRKM; 'extrap:6' / 'extrap:6:midpoint' -> rk.extrap."""
    if spec.startswith("extrap:"):
        parts = spec.split(":")
        p = int(parts[1])
        base = parts[2] if len(parts) > 2 else "euler"
        return rk.extrap(p, base)
    return rk.loadRKM(spec)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="Methods: any nodepy loadRKM name (see --list), "
                                        "or extrap:<p>[:euler|midpoint].")
    ap.add_argument("methods", nargs="*", help="nodepy method names, e.g. DP5 Tsit5 RK44 PD8")
    ap.add_argument("--name", action="append",
                    help="C++ function name (repeat once per method; default RK_<method>)")
    ap.add_argument("--embedded", action="store_true",
                    help="use the embedded weights bhat instead of b (DP5 --embedded == the old RK6)")
    ap.add_argument("-o", "--output", help="write a header here (default: stdout)")
    ap.add_argument("--list", action="store_true", help="list explicit nodepy methods and exit")
    ap.add_argument("--all", action="store_true",
                    help="generate every explicit nodepy method, plus an _emb variant for each embedded pair")
    ap.add_argument("--selftest", action="store_true",
                    help="compile the result and check the measured convergence order")
    ap.add_argument("--cxx", help="compiler for --selftest (default $CXX, g++, clang++, nvc++)")
    args = ap.parse_args(argv)

    if args.list:
        allm = rk.loadRKM("All")
        for k in sorted(allm):
            m = allm[k]
            if not m.is_explicit():
                continue
            pair = f", embedded order {m.embedded_method.order()}" if hasattr(m, "bhat") else ""
            print(f"{k:<14s} {len(m)} stages, order {m.order()}{pair}  -- {m.name}")
        return 0

    if args.all:
        if args.methods or args.name or args.embedded:
            ap.error("--all takes no methods, --name or --embedded")
        methods, names, embedded = all_methods()
    else:
        if not args.methods:
            ap.error("give at least one method (or --list / --all)")
        names = args.name or []
        if len(names) > len(args.methods):
            ap.error("more --name than methods")
        embedded = [args.embedded] * len(args.methods)
        names = names + [_sanitize(f"RK_{s.replace(':', '_')}{'_emb' if args.embedded else ''}")
                         for s in args.methods[len(names):]]
        methods = [load_method(s) for s in args.methods]

    header = generate_header(methods, names, embedded)
    if args.output:
        Path(args.output).write_text(header)
        print(f"wrote {args.output}", file=sys.stderr)
    elif not args.selftest:
        sys.stdout.write(header)

    if args.selftest:
        return 0 if selftest(methods, names, embedded, args.cxx) else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
