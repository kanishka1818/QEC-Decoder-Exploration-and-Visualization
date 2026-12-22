# Part 1: Why decode at all: the repetition code

Redundancy plus a decoder turns an unreliable bit with error rate p into a logical bit with error rate about 3p², which is smaller whenever p < 1/2. Everything later in these pages is this idea made larger.

## 1.1 Three students and two teachers

Store one bit by copying it three times: 0 → 000, 1 → 111. Picture three students who should all give the same answer. Two teachers each watch a pair: teacher A compares students 1 and 2, teacher B compares students 2 and 3. A teacher raises a flag when their pair disagrees.

The teachers never learn the answer itself. They only learn *whether pairs agree*. That is exactly what a quantum check (stabilizer) does: it measures a parity without reading the data, so the stored quantum state is not disturbed.

| error (which student flipped) | teacher A (1 vs 2) | teacher B (2 vs 3) | flags (syndrome) |
| --- | --- | --- | --- |
| none | agree | agree | 00 |
| student 1 | disagree | agree | 10 |
| student 2 | disagree | disagree | 11 |
| student 3 | agree | disagree | 01 |

Each single flip gives a different flag pattern, so a table maps flags back to the culprit. That table is the **lookup decoder**, the first decoder in these pages ([Part 4](04_lookup.md)).

## 1.2 The same thing as a matrix

Write each teacher as a row and each student as a column, with a 1 where the teacher looks:

$$
H = \begin{pmatrix} 1 & 1 & 0 \\ 0 & 1 & 1 \end{pmatrix}, \qquad s = H e \pmod 2
$$

For e = (0,1,0) (student 2 flipped), s = (1,1). The syndrome depends only on the error, never on the stored bit, because H·(000) = H·(111) = 0. Those two words are the **codewords**: exactly the vectors with Hc = 0.

## 1.3 How much does this help? The logical error rate

Assume each bit flips independently with probability p. The decoder ("flip the student the flags point to") fails only when two or three bits flip, because then the majority is wrong:

$$
p_L \;=\; \binom{3}{2} p^2 (1-p) + p^3 \;=\; 3p^2 - 2p^3
$$

At p = 0.01 this gives p\_L ≈ 0.0003, about 33 times better. The code helps when p\_L < p, that is when 3p² − 2p³ < p, which holds for every p < 1/2. That crossover is the first example of a **threshold**: below it, adding redundancy helps; above it, redundancy makes things worse.

## 1.4 Scaling up: distance d

With d copies (d odd) and majority vote, the decoder fails when more than half the bits flip:

$$
p_L(d) \;=\; \sum_{j=(d+1)/2}^{d} \binom{d}{j} p^j (1-p)^{d-j} \;\approx\; \binom{d}{(d+1)/2}\, p^{(d+1)/2}
$$

Below threshold, each increase of d by 2 multiplies p\_L by roughly 4p, because the binomial factor also grows about fourfold. This exponential suppression is the reason anyone builds error-correcting codes, and it is what Google measured on its surface-code chip in 2024 when each distance step cut the logical error rate by about a factor of two ([Google Quantum AI, arXiv:2408.13687](https://arxiv.org/abs/2408.13687)).

## 1.5 Why the quantum case is harder

Three problems appear for qubits that the repetition code hides:

1. **No copying.** The no-cloning theorem forbids 0 → 000 for an unknown state; instead one encodes α|0⟩ + β|1⟩ → α|000⟩ + β|111⟩, which is entanglement, not copies.
2. **Two kinds of error.** A qubit can suffer a bit flip (X), a phase flip (Z), or both (Y). The repetition code above catches X only; a phase flip on any qubit changes α|000⟩ + β|111⟩ to α|000⟩ − β|111⟩ and no teacher notices. Shor's nine-qubit code fixes this by nesting two repetition codes ([Shor 1995, Phys. Rev. A 52, R2493](https://doi.org/10.1103/PhysRevA.52.R2493)).
3. **The teachers make mistakes too.** Measuring a check uses extra qubits and gates, which also fail. Decoders must then reason about errors in time as well as space ([Part 3.7](03_quantum_errors.md#37-detectors-and-the-detector-error-model)).

A readable walk-through of the three-qubit code and its quantum version is in [Roffe, "Quantum error correction: an introductory guide", arXiv:1907.11157](https://arxiv.org/abs/1907.11157), which also draws the circuits that play the teachers’ part.

---

[← Overview](index.md) | [Part 2 →](02_classical_codes.md)
