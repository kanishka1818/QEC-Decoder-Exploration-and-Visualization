# Part 8: BP post-processors: OSD, LSD, clustering, belief-matching

When BP fails to satisfy the syndrome, its soft beliefs are still useful as a ranking of which bits are most suspect. Post-processors take that ranking and solve He = s exactly on the most suspect bits. BP+OSD made quantum LDPC codes practical; LSD and ambiguity clustering make it fast.

## 8.1 Ordered statistics decoding (OSD)

OSD comes from classical soft-decision decoding ([Fossorier & Lin, IEEE Trans. Inf. Theory 41(5):1379, 1995](https://doi.org/10.1109/18.412683)). Panteleev and Kalachev adapted it to quantum codes and showed that BP+OSD gives quantum LDPC codes good finite-length performance ([arXiv:1904.02703](https://arxiv.org/abs/1904.02703)); Roffe, White, Burton and Campbell benchmarked it across code families and released the ldpc package ([arXiv:2005.07016](https://arxiv.org/abs/2005.07016)).

**OSD-0, the core step.** Let H have rank r. Sort the columns by BP's posterior, most likely flipped first. Gaussian-eliminate H in that column order to find r linearly independent columns, the **information set** [S]. Restricted to those columns, and with redundant rows dropped, H\_S is square and invertible, so

$$
e_{[S]} = H_{[S]}^{-1}\, s, \qquad e_{[\bar S]} = 0
$$

The result always satisfies He = s. Because the chosen columns are the ones BP suspects most, the solution tends to be likely. OSD-0 is exactly "trust BP's ranking, then solve the linear equations".

**Higher order.** OSD-0 forces every bit outside S to zero. Higher-order OSD tries setting some of those bits to 1 and re-solving:

$$
e_{[S]} = H_{[S]}^{-1}\,\big(s + H_{[\bar S]}\, t\big), \qquad e_{[\bar S]} = t
$$

for a set of trial vectors t, keeping the e of smallest weight Σ eᵢ wᵢ. **OSD-E** (exhaustive) tries all 2^w patterns on the w most suspect non-information bits. **OSD-CS** (combination sweep) tries all weight-1 patterns over the whole complement plus all weight-2 patterns over the first w bits; it is the common default ([Roffe et al.](https://arxiv.org/abs/2005.07016)).

## 8.2 Pseudocode

```
BP_OSD(H, s, p, order w):
    e_bp, Lam, status = BP_DECODE(H, s, p, ...)
    if status == CONVERGED: return e_bp
    order = argsort(Lam)                  # most negative LLR = most likely flipped first
    Hs = H[:, order]
    pivots, Hinv = GAUSS_ELIM(Hs)         # first r independent columns in this order
    best = solve(Hinv, s, pivots)         # OSD-0
    for t in CANDIDATES(non_pivots, w):   # OSD-E or OSD-CS trial patterns
        cand = solve(Hinv, s + Hs[:, non_pivots] t, pivots) with t placed
        if weight(cand, Lam) < weight(best, Lam): best = cand
    return unpermute(best, order)
```

**Cost.** Gaussian elimination is O(n³), which dominates. Our own readable BP+OSD took 92 s for 100 circuit-level shots of the gross code (3 rounds, p = 0.003); we have not yet profiled how much of that is elimination.

**Which beliefs to sort by.** The standard choice is the final-iteration Λ. Using the minimum, or the sum, of each bit's LLR across all iterations ranks oscillating bits better; NVIDIA's CUDA-Q QEC and IonQ's beam-search work both report gains from this ([Ye, Wecker, Delfosse, arXiv:2512.07057](https://arxiv.org/abs/2512.07057)).

## 8.3 Localised statistics decoding (BP+LSD)

OSD eliminates the whole matrix even when BP got only a small region wrong. LSD grows clusters around the unsatisfied checks, ordered by BP belief, and runs Gaussian elimination only inside each cluster, merging clusters as they meet. The authors report accuracy matching state-of-the-art decoders with lower runtime complexity below threshold, and the clusters can be solved in parallel ([Hillmann, Berent, Quintavalle, Eisert, Wille, Roffe, arXiv:2406.18655](https://arxiv.org/abs/2406.18655)). Conceptually it is the generalised Union-Find of [Part 6.5](06_union_find.md#65-why-the-original-uf-needs-column-weight-2) with BP choosing the growth order.

## 8.4 Ambiguity clustering

After BP, many corrections still fit the syndrome; they differ by elements of the kernel of H. Ambiguity clustering splits the problem into independent clusters and enumerates each cluster's kernel exactly to pick the most probable logical class, so it moves from MPE toward ML on each cluster. The authors report it up to 27 times faster than BP+OSD at matched accuracy on bivariate-bicycle codes with 0.3% circuit noise ([Wolanski & Barber, arXiv:2406.14527](https://arxiv.org/abs/2406.14527)).

## 8.5 Belief-matching and BP+UF

When the DEM has hyperedges only from Y-type correlations, as in the surface code, BP on the full hypergraph followed by matching on reweighted edges is both fast and more accurate than matching alone ([Part 5.7](05_matching.md#57-correlated-errors-x-and-y-and-belief-matching)). BP followed by generalised UF is the LDPC analogue ([Part 6.5](06_union_find.md#65-why-the-original-uf-needs-column-weight-2)).

## 8.6 How they compare

| decoder | always satisfies the syndrome? | cost | aims at |
| --- | --- | --- | --- |
| BP alone | no | O(n) per iteration | bit-wise MAP |
| BP+OSD-0 | yes | O(n³) | MPE, approx. |
| BP+OSD-CS | yes | O(n³) + O(n·w + w²) solves | MPE, better |
| BP+LSD | yes | Gaussian elimination per cluster | MPE, approx. |
| BP+AC | yes | per-cluster kernel enumeration | ML per cluster |
| Relay-BP | not guaranteed | O(n) per iteration × relay legs | MPE among found solutions |

Relay-BP's own Table I scores these families on flexible, accurate, compact and fast, and is a useful one-glance summary ([Müller et al.](https://arxiv.org/abs/2506.01779)).

---

[← Part 7](07_belief_propagation.md) | [Part 9 →](09_maximum_likelihood.md)
