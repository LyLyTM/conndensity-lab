"""Benchmark / exploration tables for conndensity-lab (15 tables).

Run:  python3 benchmarks/bench_conndensity.py
All densities are exact Fractions; decimals are for reading only.
"""

import random
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from conndensity_lab.core import (  # noqa: E402
    Graph, alpha_beta, all_connected_graphs, barbell, bipartite_f,
    bipartite_h, bridged_cubic, charge_assignment, circular_ladder,
    complete, complete_bipartite, components_of, connected_masks,
    connected_masks_reverse_search, cut_vertices, cycle, eta_injection,
    families_li, families_xywj, friendship, hypercube, inclusion_counts,
    join_minimiser, ladder, lower_bound_corollary, necklace, path,
    petersen, size_profile, star, stats, triangles, upper_bound, v123_p,
    wheel,
)


def fmt(fr):
    return f"{fr} ({float(fr):.6f})"


def table(title):
    print(f"\n=== {title} ===")


def main():
    t0 = time.time()

    table("1. Exhaustive labelled connected graphs n<=6: Theorem 1.1/1.4/1.6, Cor 1.5")
    for n in range(2, 7):
        cnt = cnt3 = 0
        min_a = None
        max_d3 = min_d3 = None
        eq_f = eq_up = 0
        for g in all_connected_graphs(n):
            cnt += 1
            n_count, s_total, a_avg, d = stats(g)
            if min_a is None or a_avg < min_a:
                min_a = a_avg
            assert a_avg >= Fraction(n + 2, 3)
            if g.min_degree() >= 3:
                cnt3 += 1
                assert 2 * s_total - n * n_count >= n
                assert lower_bound_corollary(n) <= d <= upper_bound(n)
                eq_f += 2 * s_total - n * n_count == n
                eq_up += d == upper_bound(n)
                max_d3 = d if max_d3 is None else max(max_d3, d)
                min_d3 = d if min_d3 is None else min(min_d3, d)
        print(f"n={n} graphs={cnt} delta>=3:{cnt3} minA={fmt(min_a)} "
              f"pathA={Fraction(n + 2, 3)}")
        if cnt3:
            print(f"    maxD(delta>=3)={fmt(max_d3)} bound={fmt(upper_bound(n))} "
                  f"minD={fmt(min_d3)} cor={fmt(lower_bound_corollary(n))} "
                  f"eq(2S-nN=n)={eq_f} eq(upper)={eq_up}")

    table("2. Lemma 2.1 identity + H/F degree distributions (delta>=3, n<=6 exhaustive; families)")
    for n in (5, 6):
        hdeg, fdeg, wdeg = Counter(), Counter(), Counter()
        for g in all_connected_graphs(n):
            if g.min_degree() < 3:
                continue
            masks = connected_masks(g)
            n_count, s_total, _, _ = stats(g, masks)
            x_fam, y_fam, w_fam, j_fam = families_xywj(g, masks)
            assert 2 * s_total - n * n_count == n + len(w_fam) - len(y_fam)
            assert len(j_fam) == len(x_fam)
            adj_f, adj_h, _ = bipartite_f(g, masks)
            for s in adj_h.values():
                hdeg[len(s)] += 1
            for s in adj_f.values():
                fdeg[len(s)] += 1
            wd = Counter()
            for s in adj_f.values():
                for w in s:
                    wd[w] += 1
            for w in w_fam:
                wdeg[wd.get(w, 0)] += 1
        print(f"n={n} H-deg(Y)={sorted(hdeg.items())} F-deg(Y)={sorted(fdeg.items())} "
              f"F-deg(W)={sorted(wdeg.items())}")
    for name, g in [("bridged-cubic10", bridged_cubic()), ("barbell4,4", barbell(4, 4)),
                    ("friendship4(delta2)", friendship(4)), ("path8", path(8))]:
        masks = connected_masks(g)
        _, y_fam, w_fam, _ = families_xywj(g, masks)
        adj_f, adj_h, added = bipartite_f(g, masks)
        wd = Counter()
        for s in adj_f.values():
            for w in s:
                wd[w] += 1
        print(f"{name}: |Y|={len(y_fam)} |W|={len(w_fam)} H-deg1(Y)="
              f"{sum(1 for s in adj_h.values() if len(s) == 1)} added={len(added)} "
              f"maxF-deg(W)={max(wd.get(w, 0) for w in w_fam)}")

    table("3. 2-connected equality: cycles attain 2S-nN=n, H 2-regular both sides")
    for n in range(3, 13):
        g = cycle(n)
        masks = connected_masks(g)
        n_count, s_total, _, d = stats(g, masks)
        adj_h = bipartite_h(g, masks)
        print(f"C{n}: N={n_count} D={fmt(d)} 2S-nN={2 * s_total - n * n_count} "
              f"H-deg(Y)={sorted(Counter(len(s) for s in adj_h.values()).items())}")

    table("4. Cubic necklace: D -> 5/6, gap coefficient k*(5/6-D)")
    for k in range(2, 10):
        g = necklace(k)
        masks = connected_masks_reverse_search(g)
        n_count, s_total, _, d = stats(g, masks)
        print(f"k={k} n={g.n} N={n_count} D={fmt(d)} "
              f"k*(5/6-D)={float(k * (Fraction(5, 6) - d)):.6f} "
              f"bound-D={float(upper_bound(g.n) - d):.6f} "
              f"profile_peak={max(size_profile(g, masks))}")

    table("5. Families at comparable order: D, F=2S-nN, inclusion range")
    fams = [("P12", path(12)), ("C12", cycle(12)), ("star12", star(12)),
            ("ladder6", ladder(6)), ("circ-ladder6", circular_ladder(6)),
            ("necklace3", necklace(3)), ("Petersen", petersen()),
            ("Q3", hypercube(3)), ("Q4", hypercube(4)),
            ("K3,3", complete_bipartite(3, 3)), ("wheel9", wheel(9)),
            ("join(8,3)", join_minimiser(8, 3)), ("K8", complete(8)),
            ("bridged-cubic", bridged_cubic()), ("barbell4,4", barbell(4, 4))]
    for name, g in fams:
        masks = connected_masks_reverse_search(g)
        n_count, s_total, _, d = stats(g, masks)
        inc = inclusion_counts(g, masks)
        print(f"{name}: n={g.n} N={n_count} D={fmt(d)} F={2 * s_total - g.n * n_count} "
              f"incl=[{float(Fraction(min(inc), n_count)):.4f},"
              f"{float(Fraction(max(inc), n_count)):.4f}]")

    table("6. Lemma 3.3 slack + charge cap, exhaustive n<=6")
    for n in range(2, 7):
        slack = Counter()
        viol = 0
        for g in all_connected_graphs(n):
            v1, v2, v3, p_pairs = v123_p(g)
            slack[4 * v1 - 8 - (v3 + len(p_pairs))] += 1
            charge, adj_t, _ = charge_assignment(g)
            assert sum(charge.values()) == v3 + len(p_pairs)
            for node, nb in adj_t.items():
                if len(nb) >= 2 and charge[node] > 4 * (len(nb) - 2):
                    viol += 1
                if len(nb) == 1 and charge[node] != 0:
                    viol += 1
        print(f"n={n} slack min={min(slack)} dist[:5]={sorted(slack.items())[:5]} "
              f"charge violations={viol}")

    table("7. Eq (5) slack per connected set + eq (8) decomposition")
    for name, g in [("K4", complete(4)), ("K6", complete(6)),
                    ("necklace3", necklace(3)), ("Petersen", petersen()),
                    ("bridged-cubic", bridged_cubic()),
                    ("barbell4,4", barbell(4, 4)), ("join(8,3)", join_minimiser(8, 3))]:
        masks = connected_masks(g)
        n_count, s_total, _, d = stats(g, masks)
        alpha, _ = alpha_beta(g, masks)
        _, y_fam, _, _ = families_xywj(g, masks)
        l_fam, i_fam = families_li(g, masks)
        slacks = []
        for u in masks:
            if u.bit_count() >= 2:
                sub, _ = g.induced(u)
                _, v2, _, p_pairs = v123_p(sub)
                slacks.append(5 * alpha[u] - u.bit_count() - 2
                              - (len(p_pairs) - v2 + 6))
        lhs = 5 * g.n * n_count - 6 * s_total - 2 * n_count - 5 * len(y_fam)
        rhs = len(i_fam) - len(l_fam) + 6 * n_count - 9 * g.n + 4 * triangles(g)
        print(f"{name}: D={float(d):.6f} boundgap={float(upper_bound(g.n) - d):.6f} "
              f"eq5 slack min/avg/max={min(slacks)}/"
              f"{float(Fraction(sum(slacks), len(slacks))):.3f}/{max(slacks)} "
              f"|L|={len(l_fam)} |I|={len(i_fam)} t={triangles(g)} |Y|={len(y_fam)} "
              f"eq8 lhs-rhs={lhs - rhs}")

    table("8. Lemma 3.4 eta: |L| vs |I| (cubic equality vs delta>3 strict)")
    for name, g in [("necklace3", necklace(3)), ("Petersen", petersen()),
                    ("bridged-cubic", bridged_cubic()), ("Q3", hypercube(3)),
                    ("circ-ladder4", circular_ladder(4)),
                    ("join(8,3)", join_minimiser(8, 3)), ("K6", complete(6)),
                    ("wheel9", wheel(9))]:
        masks = connected_masks(g)
        l_fam, i_fam = families_li(g, masks)
        eta = eta_injection(g, masks)
        print(f"{name}: delta={g.min_degree()} |L|={len(l_fam)} |I|={len(i_fam)} "
              f"eta injective={len(set(eta.values())) == len(eta)}")

    table("9. Edge addition monotonicity, exhaustive transitions n=6")
    n = 6
    pairs = list(combinations(range(n), 2))
    dmap = {}
    for bits in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
        g = Graph(n, edges)
        if g.is_connected():
            dmap[bits] = stats(g)[3]
    up = down = same = 0
    worst_up = worst_down = None
    for bits, d in dmap.items():
        for i in range(len(pairs)):
            if not bits >> i & 1 and bits | (1 << i) in dmap:
                delta = dmap[bits | (1 << i)] - d
                up += delta > 0
                down += delta < 0
                same += delta == 0
                if worst_up is None or delta > worst_up[0]:
                    worst_up = (delta, bits, i)
                if worst_down is None or delta < worst_down[0]:
                    worst_down = (delta, bits, i)
    print(f"transitions up={up} down={down} same={same}")
    for lab, w in (("max jump", worst_up), ("max drop", worst_down)):
        edges = [pairs[i] for i in range(len(pairs)) if w[1] >> i & 1]
        print(f"{lab}: {fmt(w[0])} from edges={edges} D={fmt(dmap[w[1]])} "
              f"add {pairs[w[2]]} -> D={fmt(dmap[w[1] | (1 << w[2])])}")

    table("10. Size profile shape, exhaustive n<=6 (unimodal? log-concave?)")
    for n in range(3, 7):
        nonuni = logbad = total = 0
        for g in all_connected_graphs(n):
            total += 1
            prof = size_profile(g)[1:]
            peak = max(range(len(prof)), key=lambda i: prof[i])
            if (any(prof[i] > prof[i + 1] for i in range(peak))
                    or any(prof[i] < prof[i + 1]
                           for i in range(peak, len(prof) - 1))):
                nonuni += 1
            if any(prof[i] ** 2 < prof[i - 1] * prof[i + 1]
                   for i in range(1, len(prof) - 1)):
                logbad += 1
        print(f"n={n} graphs={total} non-unimodal={nonuni} "
              f"not log-concave={logbad}")

    table("11. Complement pairing: connected sets whose complement is connected")
    for name, g in [("necklace3", necklace(3)), ("Petersen", petersen()),
                    ("K6", complete(6)), ("C9", cycle(9)), ("P9", path(9)),
                    ("bridged-cubic", bridged_cubic())]:
        masks = set(connected_masks(g))
        full = (1 << g.n) - 1
        both = sum(1 for u in masks if full ^ u in masks)
        print(f"{name}: {both}/{len(masks)} = {float(Fraction(both, len(masks))):.4f}")

    table("12. Local search (seeded edge flips, delta>=3) for max/min D, n=7..12")
    def search(n, mode, seed, restarts=8, iters=2500):
        rng = random.Random(seed)
        pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
        best = None
        for _ in range(restarts):
            perm = list(range(n))
            rng.shuffle(perm)
            edges = {tuple(sorted((perm[i], perm[(i + 1) % n])))
                     for i in range(n)}
            edges |= {p for p in pairs if rng.random() < 0.35}
            g = Graph(n, edges)
            if g.min_degree() < 3:
                continue
            cur = stats(g, connected_masks_reverse_search(g))[3]
            for _ in range(iters):
                p = rng.choice(pairs)
                e2 = set(edges)
                e2.symmetric_difference_update({p})
                g2 = Graph(n, e2)
                if g2.min_degree() < 3 or not g2.is_connected():
                    continue
                d = stats(g2, connected_masks_reverse_search(g2))[3]
                if (mode == "max" and d >= cur) or (mode == "min" and d <= cur):
                    edges, cur = e2, d
            if best is None or (mode == "max" and cur > best[0]) \
                    or (mode == "min" and cur < best[0]):
                best = (cur, sorted(edges))
        return best

    for n in (7, 8, 9, 10, 12):
        cur, edges = search(n, "max", n)
        print(f"n={n} maxD~{fmt(cur)} bound={float(upper_bound(n)):.6f} "
              f"deg={Graph(n, edges).degrees()} edges={edges}")
    for n in (7, 8):
        cur, edges = search(n, "min", 100 + n)
        print(f"n={n} minD~{fmt(cur)} cor={float(lower_bound_corollary(n)):.6f} "
              f"deg={Graph(n, edges).degrees()}")

    table("13. Join minimiser H_{n,k} vs K_n (Chen-Ma family)")
    for n in range(6, 13):
        row = []
        for k in (3, 4, 5):
            if k + 1 < n:
                row.append(f"k={k}:D={float(stats(join_minimiser(n, k))[3]):.6f}")
        print(f"n={n} K_n D={float(stats(complete(n))[3]):.6f} " + " ".join(row))

    table("14. Random G(n,p) conditioned on connected + delta>=3 (seeded)")
    rng = random.Random(7)
    for n, p in [(12, 0.4), (12, 0.6), (16, 0.3), (16, 0.5)]:
        ds = []
        for _ in range(200):
            e = [(a, b) for a in range(n) for b in range(a + 1, n)
                 if rng.random() < p]
            g = Graph(n, e)
            if g.is_connected() and g.min_degree() >= 3:
                ds.append(stats(g, connected_masks_reverse_search(g))[3])
        if ds:
            print(f"n={n} p={p} kept={len(ds)} D min/avg/max="
                  f"{float(min(ds)):.6f}/{float(sum(ds) / len(ds)):.6f}/"
                  f"{float(max(ds)):.6f}")

    table("15. Trees: path vs star vs caterpillar vs binary tree D")
    def caterpillar(m):
        e = [(i, i + 1) for i in range(m - 1)] + [(i, m + i) for i in range(m)]
        return Graph(2 * m, e)

    def binary_tree(h):
        n = 2 ** (h + 1) - 1
        return Graph(n, [((i - 1) // 2, i) for i in range(1, n)])

    for name, g in [("P15", path(15)), ("star15", star(15)),
                    ("caterpillar7", caterpillar(7)),
                    ("binary h=3", binary_tree(3)),
                    ("binary h=4", binary_tree(4))]:
        masks = connected_masks_reverse_search(g)
        n_count, s_total, a_avg, d = stats(g, masks)
        print(f"{name}: n={g.n} N={n_count} A={fmt(a_avg)} D={fmt(d)}")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
