import random
import unittest
from collections import Counter
from fractions import Fraction

from conndensity_lab.core import (
    Graph, alpha_beta, all_connected_graphs, barbell, bipartite_f,
    bipartite_h, block_cut_tree, blocks, bridged_cubic, charge_assignment,
    circular_ladder, complete, complete_bipartite, connected_masks,
    connected_masks_reverse_search, cut_vertices, cycle, eta_injection,
    families_li, families_xywj, friendship, hypercube, inclusion_counts,
    join_minimiser, ladder, lower_bound_corollary, necklace, path,
    petersen, phi_injection, size_profile, star, stats, triangles,
    upper_bound, v123_p, wheel,
)


class TestEnumeration(unittest.TestCase):
    def test_reverse_search_matches_oracle_random(self):
        rng = random.Random(1)
        for n in range(2, 11):
            for _ in range(30):
                e = [(a, b) for a in range(n) for b in range(a + 1, n)
                     if rng.random() < 0.4]
                g = Graph(n, e)
                self.assertEqual(connected_masks(g),
                                 connected_masks_reverse_search(g))

    def test_path_formula(self):
        for n in range(2, 13):
            n_count, s_total, a_avg, d = stats(path(n))
            self.assertEqual(n_count, n * (n + 1) // 2)
            self.assertEqual(a_avg, Fraction(n + 2, 3))

    def test_complete_formula(self):
        for n in range(2, 9):
            n_count, s_total, a_avg, d = stats(complete(n))
            self.assertEqual(n_count, 2 ** n - 1)
            self.assertEqual(s_total, n * 2 ** (n - 1))
            self.assertEqual(d, lower_bound_corollary(n))

    def test_cycle_equality_f_equals_n(self):
        # 2-connected equality case of 2S - nN >= n beyond K_n.
        for n in range(3, 11):
            n_count, s_total, _, _ = stats(cycle(n))
            self.assertEqual(n_count, n * (n - 1) + 1)
            self.assertEqual(2 * s_total - n * n_count, n)

    def test_profile_and_inclusion_sum(self):
        for g in (petersen(), necklace(3), hypercube(3), bridged_cubic()):
            masks = connected_masks(g)
            n_count, s_total, _, _ = stats(g, masks)
            self.assertEqual(sum(size_profile(g, masks)), n_count)
            self.assertEqual(sum(inclusion_counts(g, masks)), s_total)

    def test_necklace_cubic_and_density_rises(self):
        ds = []
        for k in range(2, 8):
            g = necklace(k)
            self.assertTrue(all(d == 3 for d in g.degrees()))
            ds.append(stats(g, connected_masks_reverse_search(g))[3])
        self.assertEqual(ds, sorted(ds))
        self.assertTrue(all(d < Fraction(5, 6) for d in ds))

    def test_necklace_gap_coefficient(self):
        # k*(5/6 - D) grows towards ~0.87, far above the 0.3 forced
        # by Theorem 1.6's coefficient.
        vals = []
        for k in range(2, 9):
            g = necklace(k)
            d = stats(g, connected_masks_reverse_search(g))[3]
            vals.append(k * (Fraction(5, 6) - d))
        self.assertEqual(vals, sorted(vals))
        self.assertGreater(vals[-1], Fraction(4, 5))
        self.assertLess(vals[-1], Fraction(9, 10))


class TestExhaustiveSmall(unittest.TestCase):
    def test_theorems_n_up_to_5(self):
        for n in range(2, 6):
            for g in all_connected_graphs(n):
                masks = connected_masks(g)
                n_count, s_total, a_avg, d = stats(g, masks)
                # Theorem 1.1 (path minimises A)
                self.assertGreaterEqual(a_avg, Fraction(n + 2, 3))
                if a_avg == Fraction(n + 2, 3):
                    self.assertEqual(sorted(g.degrees()),
                                     [1, 1] + [2] * (n - 2) if n > 2 else [1, 1])
                if g.min_degree() >= 3:
                    self.assertGreaterEqual(2 * s_total - n * n_count, n)
                    self.assertLessEqual(d, upper_bound(n))
                    self.assertGreaterEqual(d, lower_bound_corollary(n))

    def test_extremal_n5_n6(self):
        # n=5: max D = 76/145 (K5 minus a matching of 2 edges),
        # min D = 16/31 = K5.  n=6: max 9/17 (prism), min 32/63 = K6.
        for n, want_max, want_min in ((5, Fraction(76, 145), Fraction(16, 31)),
                                      (6, Fraction(9, 17), Fraction(32, 63))):
            ds = [stats(g)[3] for g in all_connected_graphs(n)
                  if g.min_degree() >= 3]
            self.assertEqual(max(ds), want_max)
            self.assertEqual(min(ds), want_min)

    def test_upper_bound_equality_only_k4(self):
        for n in range(4, 7):
            eq = [g for g in all_connected_graphs(n)
                  if g.min_degree() >= 3 and stats(g)[3] == upper_bound(n)]
            self.assertEqual(len(eq), 1 if n == 4 else 0)


class TestSection2(unittest.TestCase):
    def test_lemma21_identity_all_graphs_n5(self):
        for g in all_connected_graphs(5):
            masks = connected_masks(g)
            n_count, s_total, _, _ = stats(g, masks)
            x_fam, y_fam, w_fam, j_fam = families_xywj(g, masks)
            self.assertEqual(2 * s_total - g.n * n_count,
                             g.n + len(w_fam) - len(y_fam))
            self.assertEqual(len(j_fam), len(x_fam))

    def test_h_degrees_2connected(self):
        # Lemmas 2.2-2.3 plus 2-connectivity: H-degree >= 2 on Y side
        # (in fact >= 2 here) and <= 2 on W side, so |Y| <= |W|.
        for g in (cycle(8), petersen(), hypercube(3), necklace(3),
                   wheel(9), complete_bipartite(3, 3)):
            masks = connected_masks(g)
            _, y_fam, w_fam, _ = families_xywj(g, masks)
            adj_h = bipartite_h(g, masks)
            self.assertTrue(all(len(s) >= 2 for s in adj_h.values()))
            wdeg = Counter()
            for s in adj_h.values():
                for w in s:
                    wdeg[w] += 1
            self.assertTrue(all(wdeg.get(w, 0) <= 2 for w in w_fam))
            self.assertLessEqual(len(y_fam), len(w_fam))

    def test_f_degrees_delta3_with_bridge(self):
        g = bridged_cubic()
        masks = connected_masks(g)
        _, y_fam, w_fam, _ = families_xywj(g, masks)
        adj_f, adj_h, added = bipartite_f(g, masks)
        # Added edges are genuinely needed: 118 Y-vertices have
        # H-degree exactly 1.
        self.assertEqual(sum(1 for s in adj_h.values() if len(s) == 1), 118)
        self.assertEqual(len(added), 118)
        self.assertTrue(all(len(s) >= 2 for s in adj_f.values()))
        wdeg = Counter()
        for s in adj_f.values():
            for w in s:
                wdeg[w] += 1
        self.assertTrue(all(wdeg.get(w, 0) <= 2 for w in w_fam))

    def test_f_fails_without_delta3(self):
        # Friendship graph (delta = 2): the same construction gives a
        # W-vertex of F-degree 4, so Lemma 2.6 needs delta >= 3.
        g = friendship(4)
        masks = connected_masks(g)
        _, _, w_fam, _ = families_xywj(g, masks)
        adj_f, _, _ = bipartite_f(g, masks)
        wdeg = Counter()
        for s in adj_f.values():
            for w in s:
                wdeg[w] += 1
        self.assertEqual(max(wdeg.get(w, 0) for w in w_fam), 4)

    def test_phi_injection_is_injective(self):
        g = bridged_cubic()
        for y in range(g.n):
            from conndensity_lab.core import components_of
            for comp in components_of(g, ((1 << g.n) - 1) ^ (1 << y)):
                phi = phi_injection(g, y, comp)
                self.assertEqual(len(set(phi.values())), len(phi))
                self.assertTrue(all(s and not s & ~comp
                                    for s in phi.values()))


class TestSection3(unittest.TestCase):
    def test_lemma33_and_charge_n5(self):
        for g in all_connected_graphs(5):
            v1, v2, v3, p_pairs = v123_p(g)
            self.assertLessEqual(v3 + len(p_pairs), 4 * v1 - 8)
            charge, adj_t, _ = charge_assignment(g)
            self.assertEqual(sum(charge.values()), v3 + len(p_pairs))
            leaves = {node for node, nb in adj_t.items() if len(nb) == 1}
            self.assertEqual(leaves, {('v', v) for v in range(g.n)
                                      if v not in cut_vertices(g)})
            for node, nb in adj_t.items():
                if len(nb) >= 2:
                    self.assertLessEqual(charge[node], 4 * (len(nb) - 2))
                else:
                    self.assertEqual(charge[node], 0)

    def test_block_cut_tree_is_tree(self):
        for g in (bridged_cubic(), necklace(3), barbell(4, 4), path(7)):
            adj_t, blks = block_cut_tree(g)
            self.assertEqual(sum(len(s) for s in adj_t.values()),
                             2 * (len(adj_t) - 1))
            self.assertEqual(sorted(blocks(g)), sorted(blks))

    def test_eq5_per_connected_set(self):
        for g in (necklace(3), petersen(), bridged_cubic()):
            masks = connected_masks(g)
            alpha, _ = alpha_beta(g, masks)
            for u in masks:
                if u.bit_count() == 1:
                    self.assertEqual(5 * alpha[u] - 1 - 2, -3)
                    continue
                sub, _ = g.induced(u)
                v1, v2, v3, p_pairs = v123_p(sub)
                self.assertEqual(alpha[u], v1)
                self.assertGreaterEqual(5 * alpha[u] - u.bit_count() - 2,
                                        len(p_pairs) - v2 + 6)

    def test_alpha_beta_bijection_counts(self):
        for g in (necklace(3), petersen(), path(9)):
            masks = connected_masks(g)
            alpha, beta = alpha_beta(g, masks)
            self.assertEqual(sum(alpha.values()), sum(beta.values()))

    def test_eta_injection_and_cubic_equality(self):
        # Lemma 3.4; for cubic graphs eta is a bijection |L| = |I|.
        for g in (necklace(3), petersen(), bridged_cubic(),
                  circular_ladder(4), hypercube(3)):
            masks = connected_masks(g)
            l_fam, i_fam = families_li(g, masks)
            eta = eta_injection(g, masks)
            self.assertEqual(len(set(eta.values())), len(eta))
            self.assertTrue(set(eta.values()) <= i_fam)
            self.assertEqual(len(l_fam), len(i_fam))
        # delta > 3: strict inequality.
        g = join_minimiser(8, 3)
        l_fam, i_fam = families_li(g)
        self.assertLess(len(l_fam), len(i_fam))

    def test_eq8_identity(self):
        for g in (complete(5), necklace(3), petersen(), barbell(4, 4)):
            masks = connected_masks(g)
            n_count, s_total, _, _ = stats(g, masks)
            _, y_fam, _, _ = families_xywj(g, masks)
            l_fam, i_fam = families_li(g, masks)
            lhs = 5 * g.n * n_count - 6 * s_total - 2 * n_count - 5 * len(y_fam)
            rhs = len(i_fam) - len(l_fam) + 6 * n_count - 9 * g.n \
                + 4 * triangles(g)
            self.assertGreaterEqual(lhs, rhs)


class TestFamilies(unittest.TestCase):
    def test_join_minimiser_above_complete(self):
        for n in range(6, 11):
            for k in (3, 4):
                if k + 1 < n:
                    self.assertGreater(stats(join_minimiser(n, k))[3],
                                       stats(complete(n))[3])

    def test_density_not_monotone_in_edges(self):
        # K6 is denser in edges but lower in D than the prism.
        self.assertLess(stats(complete(6))[3], stats(circular_ladder(3))[3])
        self.assertLess(stats(path(8))[3], stats(cycle(8))[3])

    def test_star_ladder_wheel_values(self):
        self.assertEqual(stats(star(6))[3], Fraction(39, 74))
        self.assertGreater(stats(ladder(6))[3], stats(cycle(12))[3])
        self.assertGreater(stats(wheel(9))[3], Fraction(1, 2))

    def test_inclusion_probability_extremes(self):
        g = bridged_cubic()
        masks = connected_masks(g)
        inc = inclusion_counts(g, masks)
        # Bridge endpoints lie in > 4/5 of all connected sets.
        self.assertGreater(Fraction(inc[4], len(masks)), Fraction(4, 5))
        self.assertEqual(inc[4], inc[9])


if __name__ == "__main__":
    unittest.main()
