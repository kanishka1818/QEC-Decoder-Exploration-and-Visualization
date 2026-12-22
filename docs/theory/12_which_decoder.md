# Part 12: Which decoder for which code

Two numbers, the number of syndromes and the most flags one fault can raise, already rule decoders in or out. Degeneracy and noise correlations then decide among the rest. For errors on data qubits, both numbers come from H. For circuit noise, read them off the DEM. The table below collects the result.

```mermaid
flowchart TD
  S["Code and noise: check matrix H for data-only errors, detector error model for circuit noise"] --> Q1{"Few syndromes, 2^(n-k)?"}
  Q1 -->|yes| A1["Lookup table: exact and instant"]
  Q1 -->|no| Q2{"At most 2 flags per fault, counting X and Z checks separately?"}
  Q2 -->|yes| Q3{"Do single faults flag X and Z checks together?"}
  Q3 -->|no| A2["Matching, or Union-Find when speed matters most"]
  Q3 -->|yes| A3["Matching still runs but loses accuracy; belief-matching wins some back"]
  Q2 -->|no| Q4{"Need the optimum as a reference?"}
  Q4 -->|yes| A4["Tesseract, MWPF or a tensor network"]
  Q4 -->|no| A5["BP family: BP+OSD, BP+LSD, Relay-BP"]
```

Neural decoders can replace any branch once trained on the device's own data.

The first two questions are exact checks on H or the DEM. The other two depend on the noise and on what the user wants, which is why the table cannot come from the polynomials alone.

| decoder | what it needs from the code | what it optimises | cost per shot | codes in our catalogue it fits |
| --- | --- | --- | --- | --- |
| Lookup | 2^(n−k) small enough to store | ML or MPE, exact | O(1) after building | repetition, five-qubit, Steane, Shor, surface d = 3 |
| MWPM | at most 2 flags per fault: column weight ≤ 2 in H, or in the DEM after splitting ([Part 5.8](05_matching.md#58-when-matching-applies)) | MPE on a graph | near-linear in practice | repetition, Shor, surface, toric, HGP(rep) |
| Union-Find | as MWPM (original form) | approximate MPE | O(n α(n)) | as MWPM |
| Belief-matching | graph-like apart from Y correlations | closer to ML than MWPM | BP + matching | surface, toric under circuit noise |
| BP alone | any H; best without degeneracy or short cycles | bit-wise MAP | O(n) per iteration | often fails on quantum codes ([Part 7.6](07_belief_propagation.md#76-why-bp-fails-on-quantum-codes)) |
| BP+OSD / BP+LSD | any H | approximate MPE | O(n³) / per cluster | runs on all, including BB codes and HGP(Hamming); not always the most accurate (see below) |
| Relay-BP | any H | lightest of several BP solutions | O(n) per iteration × legs | BB codes, surface |
| Tesseract / MWPF | any DEM | MPE (MWPF certifies when the gap is 0) | high | colour, BB codes, as references |
| Tensor network | 2D local codes | ML | O(n χ³) | surface, toric, colour |
| Neural | training data from the device | ML for the trained noise | one network pass | small codes; surface at large effort |

**What our pilot says so far** (10,000 shots per code, one error rate, one seed, so treat it as a first look):

- Matching stayed close to the best decoder with data-only errors and lost ground under circuit noise. The numbers are in [Part 5.8](05_matching.md#58-when-matching-applies).
- BP+OSD runs on any H, but it is not always the best choice. On the Steane code with data-only errors it failed 703 times, against 413 for Tesseract on the same shots. We do not know why yet.

Five properties of a code map onto this table: syndrome count decides lookup, flags per fault decide matching and UF, CSS-ness decides whether X and Z can be decoded separately, 4-cycles and degeneracy predict BP's trouble. Degeneracy cannot be read off directly; it needs the BP test described in [Part 7.6](07_belief_propagation.md#76-why-bp-fails-on-quantum-codes).

---

[← Part 11](11_real_time.md) | [References →](references.md)
