# Part 9: Towards maximum likelihood: tensor networks, MWPF, Tesseract, integer programming

These decoders aim at the true optimum, either the most likely error (MPE) on a hypergraph or the most likely logical class (ML). They are the accuracy references against which faster decoders are judged, and they cost more time.

## 9.1 Integer programming: MPE as an exact optimisation

Write MPE directly as a 0/1 program and hand it to a solver:

$$
\min_{f \in \{0,1\}^m} \sum_j w_j f_j \quad \text{s.t.} \quad H f = s \pmod 2
$$

The mod 2 is linearised with an integer slack per check: Σᵢ H\_{ji} fᵢ − 2 kⱼ = sⱼ, kⱼ ∈ ℤ≥0. This is exact for any code but exponential in the worst case ([Landahl, Anderson, Rice, arXiv:1108.5738](https://arxiv.org/abs/1108.5738), for colour codes). qdec's own MWPM decoder already falls back to a scipy MILP of this form above 20 defects.

## 9.2 MWPF: blossom for hypergraphs

Minimum-Weight Parity Factor generalises the blossom LP of [Part 5.3](05_matching.md#53-the-blossom-algorithm) to hyperedges. A **parity factor** is a set of hyperedges whose boundary is exactly the lit detectors. The LP relaxation keeps one constraint per "invalid subgraph" (the hypergraph analogue of an odd set), handled implicitly by dual variables that grow as in blossom. The solver returns a solution plus a **proximity bound**: the gap between the primal and dual objectives. A gap of zero certifies that the answer is the exact MPE. MWPF reduces to MWPM on graphs, and UF and hypergraph UF fit the same framework with non-zero gaps ([Wu, Li, Chang, Puri, Zhong, arXiv:2508.04969](https://arxiv.org/abs/2508.04969); [mwpf on PyPI](https://pypi.org/project/mwpf/)).

The catch is time. Hypergraph MWPF is NP-hard, so MWPF clusters the problem and limits cluster size (`cluster_node_limit`). One independent comparison on a $[[288, 8, 12]]$ tile code found MWPF 10–32 times worse than BP+OSD at d = 9 with the limits it could afford, while MWPF’s authors report 1.6 times fewer logical errors than a tuned BP+OSD on a smaller bicycle code without circuit noise, so the setting matters ([arXiv:2607.05897, App. A](https://arxiv.org/abs/2607.05897)). MWPF ships its own step-by-step 3D visualiser (the Hyperion tool), shown in the paper's figures.

## 9.3 Tesseract: search for the most likely error

Tesseract treats decoding as a shortest-path search. A state is a set of chosen errors; adding an error toggles its detectors; the goal is the state with no lit detectors. Cost = Σ wⱼ. It runs A\* (Dijkstra with an admissible heuristic that lower-bounds the cost to clear the remaining detectors), plus pruning: a beam on how many detectors may stay lit, a rule that each detector is "resolved" in a fixed order, and ensembles over several detector orders ([Beni, Higgott, Shutty, arXiv:2503.10988](https://arxiv.org/abs/2503.10988); [repository](https://github.com/quantumlib/tesseract-decoder)).

```
TESSERACT(DEM, detectors D, beam b):
    pq = priority queue with (cost=0, errors={}, lit=D)
    while pq not empty:
        (g, F, lit) = pop lowest g + h(lit)       # h = admissible lower bound
        if lit empty: return F
        d = first lit detector in the chosen order
        for each error j that flips d:
            lit2 = lit XOR detectors(j)
            if |lit2| > min_lit_seen + b: continue   # beam pruning
            push (g + w_j, F ∪ {j}, lit2)
```

It is a most-likely-error decoder for any DEM, including hyperedges, so it suits colour codes and bivariate-bicycle codes. It exposes the chosen errors (`decode_to_errors`), which makes it a good accuracy reference for our explorer.

## 9.4 Tensor-network decoding: true ML

To compute the class probabilities of [Part 3.5](03_quantum_errors.md#35-degeneracy-the-quantum-twist) exactly, write the sum over stabilizers as a tensor network. For a 2D code each stabilizer generator and each qubit becomes a small tensor, and the network's full contraction equals P(e₀ L S). Exact contraction is exponential in general; Bravyi, Suchara and Vargo contract a planar surface-code network row by row as a **matrix product state**, truncating to bond dimension χ:

$$
P(\bar L \mid s) \;\propto\; \sum_{g \in S} P(e_0 \bar L g) \;\approx\; \operatorname{contract}_\chi\big(\mathcal{T}_{e_0 \bar L}\big), \qquad \text{cost } O(n\,\chi^3)
$$

The larger χ is, the closer this gets to optimal, and the MPS decoder clearly beats matching already at χ ≥ 4 ([Bravyi, Suchara, Vargo, arXiv:1405.4883](https://arxiv.org/abs/1405.4883)). Chubb generalised it to 2D Pauli codes, including colour and subsystem codes ([arXiv:2101.04125](https://arxiv.org/abs/2101.04125)). The renormalisation-group decoder of Duclos-Cianci and Poulin is an older, faster approximation in the same spirit ([arXiv:1006.1362](https://arxiv.org/abs/1006.1362)).

## 9.5 What they are for

| decoder | solves | exact? | practical use |
| --- | --- | --- | --- |
| integer programming | MPE, any code | yes | ground truth for small instances |
| MWPF | MPE on hypergraphs | with certificate when the gap is 0 | colour codes, small qLDPC |
| Tesseract | MPE, any DEM | near-exact with large beams | accuracy reference, colour and BB codes |
| tensor network (MPS) | ML (class probability) | as χ grows | optimal benchmark for 2D codes |

---

[← Part 8](08_bp_post_processing.md) | [Part 10 →](10_neural.md)
