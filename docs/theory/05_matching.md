# Part 5: Matching decoders

When every error flips at most two alarms, decoding becomes "pair up the lit alarms with the cheapest set of paths", which Edmonds' blossom algorithm solves exactly in polynomial time. This is why the surface code has a fast, near-optimal decoder and most other codes do not.

## 5.1 Idea: errors as strings, alarms as endpoints

In the surface code ([Kitaev, quant-ph/9707021](https://arxiv.org/abs/quant-ph/9707021); [Dennis, Kitaev, Landahl, Preskill, quant-ph/0110143](https://arxiv.org/abs/quant-ph/0110143)) each data qubit sits on an edge of a grid and each Z-check on a vertex. An X error on one qubit lights the two checks at the ends of its edge. A chain of X errors lights only the two checks at the chain's *ends*: inside the chain every check is hit twice and cancels. Physicists call the lit checks **anyons** or **defects**; errors are strings that create them in pairs.

So the decoder sees only endpoints and must redraw strings that connect them in pairs (or to the boundary). The most likely set of strings is the shortest total length. For clear pictures of this, see [Fowler, Mariantoni, Martinis, Cleland, arXiv:1208.0928](https://arxiv.org/abs/1208.0928) and [Dennis et al.](https://arxiv.org/abs/quant-ph/0110143).

## 5.2 Maths: from MPE to minimum-weight perfect matching

Build the **matching graph** G = (V, E): one node per detector, plus one virtual boundary node; one edge per fault mechanism that flips exactly two detectors (or one detector and the boundary). Give edge j the weight

$$
w_j = \log\frac{1-p_j}{p_j}
$$

from [Part 2.3](02_classical_codes.md#23-what-best-guess-means-map-and-ml). For a set of edges F, the error probability is ∏ pⱼ ∏(1−pⱼ), so minimising Σ\_{j∈F} wⱼ maximises probability. The constraint He = s says: every lit detector has an odd number of chosen edges at it, every dark one an even number. With weights ≥ 0 the optimum is a set of paths pairing lit detectors.

Reduce this to matching. Let D be the lit detectors. Build the complete graph on D, where the weight of pair (u, v) is the shortest-path distance d\_G(u, v) (Dijkstra), and add a boundary option for each u. A **perfect matching** pairs every node exactly once; the decoder finds the one of minimum total weight:

$$
\min_{M \text{ perfect matching of } D} \;\sum_{(u,v)\in M} d_G(u,v)
$$

The correction is the union of the shortest paths in M. Mod 2, overlapping paths cancel, which is harmless.

## 5.3 The blossom algorithm

Maximum matching in a *bipartite* graph is easy (augmenting paths). In a general graph, odd cycles break the augmenting-path search. Edmonds' insight was to shrink an odd cycle into a single super-node, a **blossom**, search inside the smaller graph, then expand ([Edmonds, "Paths, trees, and flowers", Canad. J. Math. 17:449, 1965](https://doi.org/10.4153/CJM-1965-045-4)). For weighted matching he formulated a linear program and proved the blossom constraints make it exact ([Edmonds 1965b, J. Res. NBS 69B:125](https://doi.org/10.6028/jres.069B.013)):

$$
\begin{aligned}
\min\;& \textstyle\sum_{e} w_e x_e \\
\text{s.t.}\;& \textstyle\sum_{e \ni v} x_e = 1 \quad \forall v \\
& \textstyle\sum_{e \subseteq B} x_e \le \frac{|B|-1}{2} \quad \forall\, B \subseteq V,\ |B| \text{ odd} \\
& x_e \ge 0
\end{aligned}
$$

There are exponentially many odd-set constraints, but the primal-dual algorithm only ever keeps O(|V|) of them active. Its dual variables y\_B can be pictured as regions growing around defects until they touch; MWPF ([Part 9.2](09_maximum_likelihood.md#92-mwpf-blossom-for-hypergraphs)) generalises exactly this picture to hypergraphs.

Cost: O(|V|³) for the classic version; Kolmogorov's Blossom V is the standard fast implementation ([Math. Prog. Comp. 1:43, 2009](https://doi.org/10.1007/s12532-009-0002-8)).

## 5.4 Pseudocode (textbook MWPM decoder)

```
MWPM_DECODE(G, w, defects D):
    if |D| odd: add boundary node b to D           # boundary absorbs one defect
    for each u in D:
        dist[u], pred[u] = DIJKSTRA(G, w, source=u)  # shortest paths
    K = complete graph on D with weight(u,v) = dist[u][v]
    allow boundary pairs: weight(u,b) = dist[u][boundary]
    M = BLOSSOM_MIN_WEIGHT_PERFECT_MATCHING(K)
    correction = 0-vector
    for (u,v) in M:
        for edge e on PATH(pred[u], v):
            correction[e] ^= 1
    return correction, L * correction           # L = observable matrix
```

## 5.5 Sparse blossom and modern implementations

Building the complete graph needs a shortest-path search from every lit detector. **Sparse blossom** (PyMatching 2) avoids it by running the blossom dual growth directly on the detector graph, with regions spreading like ripples and colliding; it decodes distance-17 surface-code circuits at 0.1% circuit noise in under one microsecond per round on a single core ([Higgott & Gidney, arXiv:2303.15933](https://arxiv.org/abs/2303.15933)). **Fusion Blossom** parallelises the same idea by solving patches and fusing them ([Wu & Zhong, arXiv:2305.08307](https://arxiv.org/abs/2305.08307)); its repository has a visual debugger.

## 5.6 Thresholds and the statistical-mechanics view

Under code-capacity bit-flip noise, MWPM on the toric code has threshold ≈ 10.3% ([Wang, Harrington, Preskill, quant-ph/0207088](https://arxiv.org/abs/quant-ph/0207088)). The optimal (ML) threshold is ≈ 10.9%.

Where does 10.9% come from? Dennis et al. mapped ML decoding to the **random-bond Ising model**: each qubit is a bond, flipped bonds are antiferromagnetic with probability p. Successful decoding corresponds to the ordered (ferromagnetic) phase. Along the **Nishimori line**, where the temperature is tied to p by

$$
e^{-2\beta J} = \frac{p}{1-p}
$$

the phase boundary sits at p\_c ≈ 0.109. MWPM corresponds to zero temperature (energy only, no entropy), which is why it loses a little: about 10.3% versus 10.9%. This is the cleanest example of the MPE-versus-ML gap from [Part 3.5](03_quantum_errors.md#35-degeneracy-the-quantum-twist).

With phenomenological noise the threshold is about 2.9%; with circuit-level depolarising noise about 0.5–1% depending on the model ([Fowler et al. 2012](https://arxiv.org/abs/1208.0928)).

## 5.7 Correlated errors: X and Y and belief-matching

Matching decodes X and Z separately, so a Y error looks like two unrelated events and is over-penalised. Fixes:

- **Correlated matching**: decode once, then lower the weights of edges correlated with the edges used, and decode again ([Fowler, arXiv:1310.0863](https://arxiv.org/abs/1310.0863)).
- **Belief-matching**: run BP on the full DEM hypergraph first, convert its marginals into new edge weights, then match. It lowers the circuit-level logical error rate of the surface code substantially and raises the threshold from about 0.82% to 0.94% under their noise model ([Higgott, Bohdanowicz, Kubica, Flammia, Campbell, arXiv:2203.04948](https://arxiv.org/abs/2203.04948)).

## 5.8 When matching applies

Matching needs every fault to raise at most two flags, counting the boundary as the partner of a single flag. Where to check this depends on the noise.

**Errors on data qubits only.** Read it off H: every column must have weight at most 2. That holds for the repetition, Shor, surface and toric codes and for some hypergraph products. It fails for Steane and other colour codes (some qubits touch three checks) and for bivariate-bicycle codes (column weight 3). Colour codes can still be matched after a projection trick that maps them onto three surface codes ([Delfosse, arXiv:1308.6207](https://arxiv.org/abs/1308.6207)), at some accuracy cost.

**Circuit noise.** H is no longer enough, because gates and measurements fail too. Check the DEM instead. These are the most flags one fault raises in qdec's three-round memory circuits for the Shor, surface and toric codes:

| detectors counted | most flags from one fault |
| --- | --- |
| X checks alone, or Z checks alone | 2 |
| X and Z checks together | 4 |

So matching still runs, once each fault is split into pieces of at most two flags. Stim does this with `decompose_errors=True`, and PyMatching matches the pieces. The price is that plain matching treats the pieces as independent and forgets that one fault caused them all. [Section 5.7](#57-correlated-errors-x-and-y-and-belief-matching) describes ways to win some of that back.

In a pilot run (10,000 shots per code, one error rate, one seed), matching on these codes failed 1.15 to 1.9 times as often as the best decoder tried under circuit noise. With data-only errors the ratio was 1.00 to 1.15. The repetition code, which has only one type of check, lost nothing in either case.

---

[← Part 4](04_lookup.md) | [Part 6 →](06_union_find.md)
