# Decoders from Scratch

A decoder is a function that reads the alarms a quantum code raises and guesses which error caused them. These pages build every major decoder from that one sentence: first the repetition code, then classical coding theory, then quantum codes, then each decoder family up to neural decoders and real-time hardware.

It is written for three readers at once:

- **Physics students** get the error model, the Pauli algebra and the statistical-mechanics view of thresholds.
- **Maths students** get the linear algebra over GF(2), the probability, and the graph theory.
- **Computer science students** get pseudocode for every decoder and its running time.

Each decoder part follows the same order: the idea in one line, where it comes from, the maths, the pseudocode, what it costs, where it fails, and the sources. Where a figure in a paper explains something better than words, the section links to that paper and names the figure.

## Notation used throughout

| symbol | meaning |
| --- | --- |
| n | number of physical bits or qubits |
| k | number of logical bits or qubits |
| d | code distance: the smallest error that goes unnoticed and changes the data |
| [n, k, d] / $[[n, k, d]]$ | classical / quantum code parameters |
| GF(2) or F2 | numbers 0 and 1, with 1 + 1 = 0 (XOR) |
| H | parity-check matrix (one row per check, one column per bit) |
| e | the error, a 0/1 vector of length n |
| s = He | the syndrome: which checks fired |
| p | physical error probability per bit or qubit |
| p\_L | logical error probability after decoding |
| wt(e) | weight: the number of 1s in e |
| LLR | log-likelihood ratio, log(P(bit = 0) / P(bit = 1)) |

## The one equation to keep in mind

Every decoder in these pages approximates the same rule. Given the syndrome s, pick the most probable explanation:

$$
\hat{e} \;=\; \arg\max_{e \,:\, He = s} \; P(e)
$$

The decoders differ only in what they treat as "the explanation" (a single error, or a whole class of equivalent errors), what structure of H they exploit, and how much time they spend. [Part 3](03_quantum_errors.md) shows why the quantum version of this rule is subtler than the classical one.

## The parts

| part | page | see it in qdec |
|---|---|---|
| 1 | [Why decode at all: the repetition code](01_repetition_code.md) |  |
| 2 | [Classical coding theory](02_classical_codes.md) |  |
| 3 | [Quantum errors and the stabilizer view](03_quantum_errors.md) |  |
| 4 | [The lookup decoder](04_lookup.md) | [notebook 05](../notebooks/05_decoding_pictures.ipynb) |
| 5 | [Matching decoders](05_matching.md) | [notebook 05](../notebooks/05_decoding_pictures.ipynb) |
| 6 | [Union-Find and peeling decoders](06_union_find.md) |  |
| 7 | [Belief propagation](07_belief_propagation.md) | [notebook 01](../notebooks/01_codes_tanner_bp.ipynb) |
| 8 | [BP post-processors: OSD, LSD, clustering, belief-matching](08_bp_post_processing.md) | [notebook 05](../notebooks/05_decoding_pictures.ipynb) |
| 9 | [Towards maximum likelihood: tensor networks, MWPF, Tesseract, integer programming](09_maximum_likelihood.md) |  |
| 10 | [Neural decoders](10_neural.md) |  |
| 11 | [Real-time decoding](11_real_time.md) |  |
| 12 | [Which decoder for which code](12_which_decoder.md) |  |

qdec implements lookup, matching, BP and BP+OSD. The other decoders are explained here but are not in the library yet.

[References](references.md)
