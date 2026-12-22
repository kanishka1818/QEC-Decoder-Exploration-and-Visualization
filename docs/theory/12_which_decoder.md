# Part 12: Which decoder for which code

Two numbers read off H or the DEM, the number of syndromes and the largest column weight, already rule decoders in or out; degeneracy and noise correlations then decide among the rest. This is the reasoning the decoder card in qdec will automate.

```mermaid
flowchart TD
  S["Code: check matrix H, or detector error model"] --> Q1{"Few syndromes, 2^(n-k)?"}
  Q1 -->|yes| A1["Lookup table: exact and instant"]
  Q1 -->|no| Q2{"Every column weight 2 or less?"}
  Q2 -->|yes| A2["Matching, or Union-Find when speed matters most"]
  Q2 -->|no| Q3{"Hyperedges only from Y errors?"}
  Q3 -->|yes| A3["Belief-matching: BP reweights the edges, then matching"]
  Q3 -->|no| Q4{"Need the optimum as a reference?"}
  Q4 -->|yes| A4["Tesseract, MWPF or a tensor network"]
  Q4 -->|no| A5["BP family: BP+OSD, BP+LSD, Relay-BP"]
```

Neural decoders can replace any branch once trained on the device's own data.

The first two questions are exact checks on the matrix. The last two need knowledge of the noise and of what the user wants, which is why the card cannot come from the polynomial alone.

| decoder | what it needs from the code | what it optimises | cost per shot | codes in our catalogue it fits |
| --- | --- | --- | --- | --- |
| Lookup | 2^(n−k) small enough to store | ML or MPE, exact | O(1) after building | repetition, five-qubit, Steane, Shor, surface d = 3 |
| MWPM | every column weight ≤ 2 | MPE on a graph | near-linear in practice | repetition, Shor, surface, toric, HGP(rep) |
| Union-Find | column weight ≤ 2 (original form) | approximate MPE | O(n α(n)) | as MWPM |
| Belief-matching | graph-like apart from Y correlations | closer to ML than MWPM | BP + matching | surface, toric under circuit noise |
| BP alone | any H; best without degeneracy or short cycles | bit-wise MAP | O(n) per iteration | often fails on quantum codes ([Part 7.6](07_belief_propagation.md#76-why-bp-fails-on-quantum-codes)) |
| BP+OSD / BP+LSD | any H | approximate MPE | O(n³) / per cluster | all, including BB codes and HGP(Hamming) |
| Relay-BP | any H | lightest of several BP solutions | O(n) per iteration × legs | BB codes, surface |
| Tesseract / MWPF | any DEM | MPE (MWPF certifies when the gap is 0) | high | colour, BB codes, as references |
| Tensor network | 2D local codes | ML | O(n χ³) | surface, toric, colour |
| Neural | training data from the device | ML for the trained noise | one network pass | small codes; surface at large effort |

The five card properties from our catalogue measurements map onto this table: syndrome count decides lookup, column weight decides matching and UF, CSS-ness decides whether X and Z can be decoded separately, 4-cycles and degeneracy predict BP's trouble. Degeneracy cannot be read off directly; it needs the BP test described in [Part 7.6](07_belief_propagation.md#76-why-bp-fails-on-quantum-codes).

---

[← Part 11](11_real_time.md) | [References →](references.md)
