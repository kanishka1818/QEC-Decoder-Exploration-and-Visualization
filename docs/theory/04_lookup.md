# Part 4: The lookup decoder

A lookup decoder stores, for each syndrome, the best correction; it is optimal and instant, and it is unusable beyond about 2³⁰ syndromes because the table has 2^(n−k) rows.

## 4.1 Idea

The students-and-teachers table of [Part 1.1](01_repetition_code.md#11-three-students-and-two-teachers) is a lookup decoder. Build it once by enumerating errors in order of probability; at run time, read one row.

## 4.2 Maths

For each syndrome s the table stores the coset leader (MPE) or, better, a representative of the most likely logical class (ML, [Part 3.5](03_quantum_errors.md#35-degeneracy-the-quantum-twist)). For small codes the ML table can be built exactly by enumerating all 2ⁿ or 4ⁿ errors and summing probabilities into each (s, L) bucket.

A table built from errors up to weight t is complete for a code that corrects t errors when every syndrome is reached; otherwise unseen syndromes need a fallback.

## 4.3 Pseudocode

```
BUILD_TABLE(H, L, p, t):                 # L = logical operators as rows
    best = {}                            # syndrome -> (prob, correction)
    for w in 0..t:
        for each error e of weight w:    # all C(n,w) supports (x3^w Pauli types if quantum)
            s = H e  (mod 2)
            if s not in best or P(e) > best[s].prob:
                best[s] = (P(e), e)
    return best

DECODE(s):
    return best[s].correction if s in best else FAIL
```

ML variant: key the dictionary on (s, L e) and accumulate P(e); at decode time return any e from the class with the largest total.

## 4.4 Cost

| quantity | value |
| --- | --- |
| table rows | up to 2^(n−k) |
| build time | Σ\_{w≤t} C(n, w) · 3^w (quantum) |
| decode time | O(1) lookup |

From our own catalogue measurements: Steane has 2⁶ syndromes, rotated surface d = 5 has 2²⁴, the gross code has 2¹³². The first is a tiny table; the last, about 5 × 10³⁹ rows, could never be stored.

## 4.5 Where it is used

- Small codes and teaching (Steane, five-qubit, d = 3 surface).
- Inside larger decoders: the same idea, handle the easy cases cheaply first, appears in Delfosse's hierarchical scheme, where a simple “lazy” decoder sits in front of a slower one ([Delfosse, "Hierarchical decoding to reduce hardware requirements", arXiv:2001.11427](https://arxiv.org/abs/2001.11427)).
- As the training target for neural decoders on small codes ([Part 10](10_neural.md)).

## 4.6 Where it fails

Exponential memory. It also cannot handle measurement errors over many rounds, because the syndrome then grows with the number of rounds.

---

[← Part 3](03_quantum_errors.md) | [Part 5 →](05_matching.md)
