# Part 6: Union-Find and peeling decoders

Union-Find trades a little accuracy for almost-linear time: grow clusters around the alarms until each cluster can explain its own alarms, then solve each cluster by peeling a spanning tree. On the toric code it reaches a 9.9% threshold against matching's 10.3%.

## 6.1 Peeling: decoding erasures in linear time

Start with the easier problem of **erasures**: some qubits are known to be lost (replaced by a random Pauli), and only those can be wrong. Delfosse and Zémor showed the erasure is decoded exactly in linear time ([arXiv:1703.01517](https://arxiv.org/abs/1703.01517)):

1. Take the erased edges. Build a **spanning forest** of them (remove edges that close cycles: a cycle's errors can be absorbed into a stabilizer).
2. Repeatedly pick a **leaf** edge (u, v), with v a leaf vertex. If v is lit, the edge must be in the error: add it to the correction and toggle u. Remove the edge.
3. When the forest is empty, every alarm has been explained.

This works because a tree has a unique edge subset with a given boundary, and peeling finds it from the leaves inward.

## 6.2 Union-Find: turning errors into erasures

For ordinary (unknown-location) errors, Delfosse and Nickerson grow a fake erasure around the alarms ([arXiv:1709.06218](https://arxiv.org/abs/1709.06218)):

1. Every lit detector starts as its own **cluster**.
2. A cluster is **odd** if it holds an odd number of lit detectors and does not touch the boundary. Odd clusters cannot be explained internally.
3. Grow every odd cluster by half an edge in all directions. When clusters meet, **merge** them.
4. Repeat until no odd cluster remains. The union of clusters is now a valid erasure.
5. Run the peeling decoder on it.

Merging uses the classic **disjoint-set (union-find)** data structure with union by size and path compression, whose amortised cost per operation is the inverse Ackermann function α(n), at most 3 for any practical n ([Tarjan, J. ACM 22:215, 1975](https://doi.org/10.1145/321879.321884)). Total cost: O(n α(n)), i.e. almost linear.

## 6.3 Pseudocode

```
UF_DECODE(G, defects D):
    parent[v] = v ; size[v] = 1 ; parity[v] = (v in D)    # one cluster per node
    support[e] = 0 for every edge                          # 0, 1/2 or 1 grown
    while some root r has parity[r]==1 and not touches_boundary[r]:
        for each odd root r:
            for each boundary edge e of cluster(r):
                support[e] += 1/2
                if support[e] == 1:                        # edge fully grown
                    (u,v) = e ; ru = FIND(u) ; rv = FIND(v)
                    if ru != rv: UNION(ru, rv)             # parity adds mod 2
    erasure = { e : support[e] == 1 }
    return PEEL(erasure, D)                                # Part 6.1

FIND(v): while parent[v] != v: parent[v] = parent[parent[v]]; v = parent[v]
         return v
UNION(a,b): attach smaller tree under larger; parity[root] ^= parity[other]
```

Weighted variants grow each edge at a speed proportional to 1/wⱼ, so likelier edges fill first ([Huang, Newman, Brown, arXiv:2004.04693](https://arxiv.org/abs/2004.04693)).

## 6.4 Accuracy and cost

| decoder | toric-code threshold (bit flip, code capacity) | time |
| --- | --- | --- |
| MWPM | 10.3% | O(n³) worst case, near-linear in practice (sparse blossom) |
| Union-Find | 9.9% | O(n α(n)) |

The matching threshold is the one in [Part 5.6](05_matching.md#56-thresholds-and-the-statistical-mechanics-view); the Union-Find one is from [Delfosse & Nickerson](https://arxiv.org/abs/1709.06218). UF is simple enough for hardware: Riverlane's collision-clustering decoder is a UF relative built for FPGA and ASIC ([Barber et al., arXiv:2309.05558](https://arxiv.org/abs/2309.05558)).

## 6.5 Why the original UF needs column weight ≤ 2

Peeling relies on each edge having two endpoints, so that "leaf edge" makes sense. With hyperedges (a fault flipping three detectors) a cluster can be valid yet have no tree structure, and peeling is undefined. Delfosse, Londe and Beverland generalised UF to LDPC codes by replacing peeling with Gaussian elimination inside each cluster, and proved it corrects every error up to a weight that grows as a power of n, for families such as quantum expander codes and toric codes in three or more dimensions ([arXiv:2103.08049](https://arxiv.org/abs/2103.08049)). In practice that version is often paired with BP first (BP+UF), and its cluster-then-solve logic is close in spirit to LSD and ambiguity clustering ([Part 8](08_bp_post_processing.md)).

---

[← Part 5](05_matching.md) | [Part 7 →](07_belief_propagation.md)
