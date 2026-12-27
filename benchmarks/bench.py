"""Benchmark tables for powgap-lab (exact Fractions throughout)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from powgap.core import (  # noqa: E402
    abelian_p_census,
    action_search,
    derived_length,
    exponent_of,
    fraction_from_orders,
    named_groups,
    order_distribution,
    quaternion_group,
    semidirect_elements,
    semidirect_fraction,
    ut3_exponent,
    ut3_fraction,
    ut_corner_fraction,
    ut_derived_length,
    ut_fp_census,
    ut_fp_exponent,
    ut_log_order,
)


def pct(f):
    return f"{float(f) * 100:.2f}%"


print("== 1. Abelian p-groups: solution set is a subgroup, gap at 1/p ==")
for p, maxlog, n in [(2, 8, 2), (2, 8, 4), (2, 8, 8), (3, 6, 3), (3, 6, 9),
                     (5, 4, 5), (5, 4, 25)]:
    rows = abelian_p_census(p, maxlog, n)
    best = max(f for _, _, f in rows)
    attaining = sum(1 for _, _, f in rows if f == best)
    print(f"p={p} n={n}: {len(rows)} groups with exponent not dividing n, "
          f"max fraction {best} ({pct(best)}), attained by {attaining}")

print("\n== 2. Semidirect C_m ⋊ (C_q)^r: census of all scalar actions ==")
for m, q, t in [(8, 2, 4), (16, 2, 8), (32, 2, 16), (9, 3, 3), (27, 3, 9),
                (25, 5, 5)]:
    for r in (1, 2, 3):
        units, dist, best, actions = action_search(m, q, r, t)
        print(f"m={m} q={q} r={r} t={t}: units {units}, "
              f"fractions {dict(sorted(dist.items()))}, max {best}")

print("\n== 3. Amalgamated dihedral C_{2^{k+1}} ⋊ (C_2)^r, t = 2^k ==")
for k in (1, 2, 3, 4):
    m = 2 ** (k + 1)
    for r in (1, 2, 4, 6, 10):
        f = semidirect_fraction(m, [2] * r, [m - 1] * r, 2 ** k)
        print(f"k={k} r={r}: |G|={m * 2 ** r}, exponent {m}, "
              f"fraction {f} ({pct(f)}), bad*log2|G| = "
              f"{float(1 - f) * (k + 1 + r):.2f}")

print("\n== 4. Order distribution, amalgamated dihedral k=3 ==")
for r in (1, 2, 3, 4):
    elems, mul, ident = semidirect_elements(16, [2] * r, [15] * r)
    dist = order_distribution(elems, mul, ident)
    print(f"r={r}: |G|={len(elems)}, orders {dict(sorted(dist.items()))}, "
          f"exponent {exponent_of(dist)}")

print("\n== 5. Heisenberg UT_3(Z_m): closed power formula ==")
for m in (4, 8, 16, 32, 9, 27, 25):
    row = {t: str(ut3_fraction(m, t)) for t in (2, 3, 4, 5, 8, 9, 16, 25)
           if t <= m}
    print(f"m={m}: exponent {ut3_exponent(m) if m <= 16 else '?'}, {row}")

print("\n== 6. UT_n(F_2) census and the corner formula n = 2^k + 1 ==")
for n in range(3, 7):
    print(f"UT_{n}(F2): exponent {ut_fp_exponent(n, 2)}, "
          f"frac g^2=1 {ut_fp_census(n, 2, 2)}, "
          f"frac g^4=1 {ut_fp_census(n, 2, 4)}")
for k in range(1, 7):
    n = 2 ** k + 1
    f = ut_corner_fraction(2, k)
    print(f"k={k}: UT_{n}(F2), t={2 ** k}, exponent {2 ** (k + 1)}, "
          f"fraction {f} ({pct(f)}), log2|G|={ut_log_order(n, 2)}, "
          f"derived length {ut_derived_length(n)}, "
          f"bad*log2|G| = {float(1 - f) * ut_log_order(n, 2):.4f}")

print("\n== 7. UT_{p^k+1}(F_p) for odd p: corner product obstruction ==")
for p in (3, 5, 7):
    for k in (1, 2, 3):
        n = p ** k + 1
        f = ut_corner_fraction(p, k)
        shown = str(f) if len(str(f)) < 40 else f"1 - {float(1 - f):.3e}"
        print(f"p={p} k={k}: UT_{n}(F{p}), t={p ** k}, "
              f"exponent {p ** (k + 1)}, fraction {shown} ({pct(f)}), "
              f"derived length {ut_derived_length(n)}")
print("census check UT_4(F3) t=3:", ut_fp_census(4, 3, 3),
      " UT_5(F3) t=3:", ut_fp_census(5, 3, 3))

print("\n== 8. Named 2-groups: dihedral / semidihedral / modular / quaternion ==")
for k in (2, 3, 4, 5):
    m = 2 ** (k + 1)
    print(f"k={k} m={m} t={2 ** k}: "
          f"dihedral {semidirect_fraction(m, [2], [m - 1], 2 ** k)}, "
          f"semidihedral {semidirect_fraction(m, [2], [2 ** k - 1], 2 ** k)}, "
          f"modular {semidirect_fraction(m, [2], [1 + 2 ** k], 2 ** k)}, "
          f"neg-modular {semidirect_fraction(m, [2], [(-(1 + 2 ** k)) % m], 2 ** k)}")
for m in (2, 4, 8, 16):
    elems, mul, ident = quaternion_group(m)
    dist = order_distribution(elems, mul, ident)
    print(f"Q{4 * m}: exponent {exponent_of(dist)}, orders "
          f"{dict(sorted(dist.items()))}, "
          f"frac g^{m}=1 {fraction_from_orders(dist, m)}")

print("\n== 9. Non-nilpotent contrast: square-free n can still be large ==")
for name, elems, mul, ident, nilp in named_groups():
    dist = order_distribution(elems, mul, ident)
    fr = {t: str(fraction_from_orders(dist, t)) for t in (2, 3, 4, 6, 9)}
    print(f"{name}: |G|={len(elems)}, exponent {exponent_of(dist)}, "
          f"nilpotent={nilp}, fractions {fr}")

print("\n== 10. Bad fraction vs log|G|: three regimes ==")
print("abelian C_{2^{k+1}} x C_2^r (bad >= 1/2), amalgamated dihedral "
      "(bad = 1/4), UT_{2^k+1}(F2) (bad = 2^{-2^k})")
for k in range(1, 7):
    n = 2 ** k + 1
    bad_ut = 1 - ut_corner_fraction(2, k)
    print(f"k={k}: UT bad {bad_ut} ~ {float(bad_ut):.2e}, "
          f"1/log2|G| = {1 / ut_log_order(n, 2):.4f}, "
          f"derived length {ut_derived_length(n)}; "
          f"amalgam bad 1/4 at log2|G|={k + 1 + 10} (r=10)")

print("\n== 11. Derived length of small groups (generic commutator census) ==")
elems, mul, ident = semidirect_elements(16, [2, 2], [15, 15])
inv = lambda g: next(h for h in elems if mul(g, h) == ident)  # noqa: E731
print("amalgamated dihedral k=3 r=2 derived length:",
      derived_length(elems, mul, ident, inv))
for name, elems, mul, ident, nilp in named_groups():
    if len(elems) <= 24:
        inv = lambda g, elems=elems, mul=mul, ident=ident: next(  # noqa: E731
            h for h in elems if mul(g, h) == ident)
        print(f"{name}: derived length {derived_length(elems, mul, ident, inv)}")

