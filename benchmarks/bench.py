"""Benchmark tables for k3sparse-lab.  Run: python3 -m benchmarks.bench"""
import time
from collections import Counter
from fractions import Fraction

from k3sparselab.core import (
    alpha_in_range, bound, c5_blowup_opt, census, greedy_sparse,
    kab_opt, kab_violations, local_search_partition, mycielski_m4,
    opt_lp, opt_sparse, opt_unbalanced, petersen, random_bipartite,
)


def table1_census():
    print("== 1. Census labelled triangle-free: exact optimum dist ==")
    for n, configs in [(6, [(2, 3), (1, 4), (3, 2), (1, 5)]),
                       (7, [(2, 3), (1, 5), (1, 6)])]:
        r = census(n, configs)
        print(f"n={n} triangle-free labelled graphs: {r['total']}")
        for k, s in configs:
            d = r[(k, s)]
            print(f"  k={k} s={s} alpha={s}/{n} in_range="
                  f"{alpha_in_range(n, k, s)} bound={bound(n, k, s)}"
                  f" (~{float(bound(n, k, s)):.3f}) worst={d['worst']}"
                  f" dist={sorted(d['dist'].items())}")
            print(f"    worst degseq: {d['worst_degseq'].most_common(3)}"
                  f" greedy_gap={sorted(d['greedy_gap'].items())}")


def table2_violations():
    print("== 2. K_{a,b} vs literal bound, alpha in range, n<=16 ==")
    v = kab_violations(16)
    print(f"violations (n,k,s,a,opt,bound): {len(v)}")
    worst_ratio = max(v, key=lambda t: Fraction(t[4], 1) / t[5])
    worst_excess = max(v, key=lambda t: t[4] - t[5])
    print("max opt/bound:", worst_ratio,
          float(Fraction(worst_ratio[4], 1) / worst_ratio[5]))
    print("max opt-bound:", worst_excess,
          float(worst_excess[4] - worst_excess[5]))
    print("examples:", v[:8])
    print("k=2 balanced excess decay (max over a of opt-bound):")
    for n in [10, 16, 22, 28, 40, 58, 82, 118, 160]:
        s = n // 2
        bd = bound(n, 2, s)
        best = max((kab_opt(a, n - a, 2, s), a) for a in range(1, n))
        print(f"  n={n} s={s} maxopt={best[0]} a={best[1]} "
              f"bound={float(bd):.2f} excess={float(best[0] - bd):+.3f} "
              f"ratio={float(Fraction(best[0], 1) / bd):.4f}")


def table3_tight():
    print("== 3. Tight family K_{n/(k+1), kn/(k+1)}, balanced ==")
    for k in range(1, 7):
        row = []
        for mult in [1, 2, 3, 5, 10, 25]:
            n = k * (k + 1) * mult
            s = n // k
            a = n // (k + 1)
            o = kab_opt(a, n - a, k, s)
            assert Fraction(o) == bound(n, k, s), (k, mult, o)
            row.append(f"n{n}:opt={o}")
        print(f"k={k} opt==bound exactly: " + " ".join(row))


def table4_a_sweep():
    print("== 4. K_{a,n-a} optimum vs a (peak at a=n/(k+1)) ==")
    for n, k in [(30, 2), (60, 2), (24, 3), (40, 4)]:
        s = n // k
        vals = [(a, kab_opt(a, n - a, k, s)) for a in range(1, n)]
        peak = max(v for _, v in vals)
        arg = [a for a, v in vals if v == peak]
        print(f"n={n} k={k} s={s} bound={bound(n, k, s)} peak={peak} "
              f"at a={arg} (n/(k+1)={n / (k + 1):.2f})")
        print("  ", vals)


def table5_alpha_sweep():
    print("== 5. Alpha sweep on tight family K_{n/(k+1),...}: opt==bound ==")
    for n, k in [(60, 1), (60, 2), (60, 3), (84, 6)]:
        a = n // (k + 1)
        row = []
        for s in range(a, n // k + 1, max(1, (n // k - a) // 6)):
            o = kab_opt(a, n - a, k, s)
            bd = bound(n, k, s)
            row.append(f"s{s}:opt{o}/bd{float(bd):.1f}")
            assert Fraction(o) == bd, (n, k, s, o, bd)
        print(f"n={n} k={k} a={a}: " + " ".join(row))


def table6_c5():
    print("== 6. Balanced C5 blow-up, k=1: opt/bound ==")
    for m in [2, 4, 6, 10, 20]:
        n = 5 * m
        row = []
        for s in sorted({3 * n // 5, 2 * n // 3, 3 * n // 4,
                         4 * n // 5, n - 1}):
            o, cs = c5_blowup_opt(m, s)
            bd = bound(n, 1, s)
            row.append(f"s{s}:{o}/{float(bd):.0f}={o / float(bd):.3f}{cs}")
        print(f"m={m} n={n}: " + " | ".join(row))


def table7_named():
    print("== 7. Petersen / Mycielski M4 exact ==")
    for name, (n, e) in [("Petersen", petersen()),
                         ("M4", mycielski_m4())]:
        for k, s in [(1, n // 2 + 1), (1, n - 2), (2, n // 2), (2, n // 2 - 1)]:
            if k * s > n:
                continue
            o = opt_sparse(n, e, k, s)
            print(f"{name} n={n} |E|={len(e)} k={k} s={s} opt={o} "
                  f"bound={float(bound(n, k, s)):.2f} "
                  f"greedy={greedy_sparse(n, e, k, s)}")


def table8_greedy():
    print("== 8. Greedy extraction vs optimum (census) ==")
    for n, configs in [(6, [(2, 3), (3, 2)])]:  # n=7 greedy in table 1
        r = census(n, configs)
        for k, s in configs:
            gap = r[(k, s)]["greedy_gap"]
            tot = sum(gap.values())
            print(f"n={n} k={k} s={s}: gap dist {sorted(gap.items())} "
                  f"fail={tot - gap[0]}/{tot} "
                  f"({(tot - gap[0]) / tot:.1%})")


def table9_lp():
    print("== 9. l_p objective vs max objective, census n=6 k=2 s=3 ==")
    # enumerate triangle-free graphs again through census machinery is
    # overkill; iterate edge subsets directly (2^15).
    from itertools import combinations
    n, k, s = 6, 2, 3
    edges_all = [(i, j) for i in range(n) for j in range(i + 1, n)]
    stats = {p: Counter() for p in [1, 2, 4]}
    total = 0
    for mask in range(1 << len(edges_all)):
        e = [edges_all[i] for i in range(len(edges_all)) if mask >> i & 1]
        adj = [0] * n
        ok = True
        for i, j in e:
            if adj[i] & adj[j]:
                ok = False
                break
            adj[i] |= 1 << j
            adj[j] |= 1 << i
        if not ok:
            continue
        total += 1
        omax = opt_sparse(n, e, k, s)
        for p in stats:
            # best l_p value; compare with l_p of a max-optimal choice
            # via: does some l_p-optimal pair attain max == omax?
            best_p = opt_lp(n, e, k, s, p)
            # enumerate pairs attaining best_p, record their max
            from k3sparselab.core import subset_counts
            counts = subset_counts(n, e, s)
            pair_maxes = []
            for (m1, c1), (m2, c2) in combinations(counts, 2):
                if m1 & m2:
                    continue
                if c1 ** p + c2 ** p == best_p:
                    pair_maxes.append(max(c1, c2))
            stats[p][min(pair_maxes) - omax] += 1
    print(f"triangle-free graphs: {total}")
    for p, c in stats.items():
        print(f"p={p}: (min max among l_p-optimal) - (optimal max) "
              f"dist {sorted(c.items())}")


def table10_ablation():
    print("== 10. Ablations + random bipartite local search ==")
    # triangles allowed: complete graph
    for n, k, s in [(6, 2, 3), (12, 2, 6), (12, 3, 4)]:
        print(f"K_{n} k={k} s={s}: opt=C(s,2)={s * (s - 1) // 2} "
              f"bound={float(bound(n, k, s)):.2f}")
    # disjointness dropped: k copies of the single sparsest set
    n, e = petersen()
    print(f"Petersen k=2 s=5 disjoint opt={opt_sparse(n, e, 2, 5)} "
          f"non-disjoint={opt_sparse(n, e, 1, 5)}")
    n, e = mycielski_m4()
    print(f"M4 k=2 s=5 disjoint opt={opt_sparse(n, e, 2, 5)} "
          f"non-disjoint={opt_sparse(n, e, 1, 5)}")
    # balance dropped, census-scale examples: K_{2,4} and K_{3,3}
    for a, b, k in [(2, 4, 2), (3, 3, 2), (1, 5, 2), (2, 5, 2)]:
        n = a + b
        e = [(i, a + j) for i in range(a) for j in range(b)]
        s = n // k
        print(f"K_{{{a},{b}}} k={k}: balanced opt={kab_opt(a, b, k, s)} "
              f"unbalanced opt={opt_unbalanced(n, e, k)} "
              f"bound={float(bound(n, k, s)):.2f}")
    # random bipartite, local search upper bounds vs abstract bound
    for a, b, p in [(30, 30, 0.5), (20, 40, 0.5), (30, 30, 0.9)]:
        n, e = random_bipartite(a, b, p, seed=1)
        for k in [2, 3]:
            if n % k:
                continue
            val = local_search_partition(n, e, k, seed=2, restarts=3)
            print(f"random K_{{{a},{b}}} p={p} |E|={len(e)} k={k}: "
                  f"local-search max<={val} "
                  f"bound={float(bound(n, k, n // k)):.1f}")


def main():
    t0 = time.time()
    for fn in [table1_census, table2_violations, table3_tight,
               table4_a_sweep, table5_alpha_sweep, table6_c5,
               table7_named, table8_greedy, table9_lp,
               table10_ablation]:
        fn()
        print(f"[{time.time() - t0:.1f}s elapsed]")
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
