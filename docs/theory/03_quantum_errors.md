# Part 3: Quantum errors and the stabilizer view

A quantum decoder solves the same equation He = s as a classical one, but over a doubled vector space, and the right target is not the most likely error but the most likely *class* of errors. That single difference, degeneracy, is why classical decoders transfer imperfectly.

## 3.1 Pauli errors and why they are enough

The single-qubit Pauli matrices are

$$
I=\begin{pmatrix}1&0\\0&1\end{pmatrix},\;
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\;
Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\;
Y=iXZ
$$

X flips |0⟩ ↔ |1⟩ (bit flip). Z flips the sign of |1⟩ (phase flip). Y does both. Any single-qubit error E, even a continuous rotation, can be written E = aI + bX + cY + dZ. When the code measures its checks, the state collapses onto one Pauli term. So **correcting Pauli errors corrects all errors**; this is the discretisation of errors ([Nielsen & Chuang, *Quantum Computation and Quantum Information*, §10.2](https://doi.org/10.1017/CBO9780511976667); [Knill & Laflamme, quant-ph/9604034](https://arxiv.org/abs/quant-ph/9604034)).

On n qubits, Pauli operators are tensor products like X⊗I⊗Z. Two Paulis either commute or anticommute; that sign is the only thing a measurement reveals.

## 3.2 Stabilizer codes

A **stabilizer** S is an abelian group of n-qubit Paulis not containing −I. The code space is every state left unchanged by all of S:

$$
\mathcal{C} = \{\,|\psi\rangle : g|\psi\rangle = |\psi\rangle \;\; \forall g \in S\,\}
$$

If S has r = n − k independent generators, the code stores k qubits ([Gottesman, PhD thesis, quant-ph/9705052](https://arxiv.org/abs/quant-ph/9705052)). Measuring a generator g on an errored state E|ψ⟩ gives +1 if E commutes with g and −1 if not. The list of signs is the **syndrome**. The teachers of [Part 1](01_repetition_code.md) are the generators Z₁Z₂ and Z₂Z₃.

**Logical operators** are Paulis that commute with every stabilizer but are not in S. They move between code states without raising an alarm. The **distance** d is the smallest weight of a logical operator. The code is written $[[n, k, d]]$.

## 3.3 The binary (symplectic) picture

Drop phases and write an n-qubit Pauli as a 2n-bit vector (x | z): xᵢ = 1 if the Pauli on qubit i has an X part, zᵢ = 1 if it has a Z part. So Y₁Z₂ = (1,0 | 1,1). Two Paulis commute exactly when the **symplectic product** is zero:

$$
\langle (x|z), (x'|z') \rangle = x\cdot z' + z\cdot x' \pmod 2
$$

Stack the generators as rows of an r × 2n matrix H = (Hₓ | H\_z). For an error e = (eₓ | e\_z) the syndrome is

$$
s = H_x e_z + H_z e_x \pmod 2
$$

This is a classical syndrome equation again, with a 2n-bit unknown. Every classical decoder can therefore be pointed at a quantum code; the question is how well it works. Reference: [Calderbank, Rains, Shor, Sloane, quant-ph/9608006](https://arxiv.org/abs/quant-ph/9608006).

## 3.4 CSS codes: two classical problems

If every generator is all-X or all-Z, the code is **CSS** (Calderbank–Shor–Steane; [Calderbank & Shor, quant-ph/9512032](https://arxiv.org/abs/quant-ph/9512032); [Steane, quant-ph/9601029](https://arxiv.org/abs/quant-ph/9601029)). Then

$$
H = \begin{pmatrix} H_X & 0 \\ 0 & H_Z \end{pmatrix}, \qquad H_X H_Z^{\mathsf T} = 0
$$

The condition HₓH\_zᵀ = 0 says X-checks and Z-checks commute. Z errors are caught by X checks (sₓ = Hₓ e\_z) and X errors by Z checks (s\_z = H\_z eₓ). Decoding splits into two independent classical problems, which is how most decoders handle the surface, colour, bivariate-bicycle and hypergraph-product codes. The price: Y errors, which are correlated X and Z, get treated as two independent events. Non-CSS codes such as the five-qubit code or the XZZX surface code ([Bonilla Ataides et al., arXiv:2009.07851](https://arxiv.org/abs/2009.07851)) need the full symplectic form.

## 3.5 Degeneracy: the quantum twist

If e and e′ differ by a stabilizer, e′ = e · g, they have the same syndrome *and the same effect on the data*, because g acts trivially on code states. Correcting with either one works. Errors therefore come in **equivalence classes** e · S, and the syndrome-compatible errors split into 4ᵏ classes, one per logical Pauli L:

$$
\{e : \sigma(e)=s\} \;=\; \bigsqcup_{L} \; e_0 \, L \, S
$$

The classical rule "pick the most likely single error" (called MPE or minimum-weight decoding) is no longer optimal. The optimal rule, **maximum-likelihood (ML) decoding**, sums each class:

$$
\hat L = \arg\max_L \sum_{g \in S} P(e_0\, L\, g)
$$

The class with many moderately likely members can beat the class holding the single most likely error. In physics language: MPE minimises *energy*, ML minimises *free energy*, and the entropy term is the number of ways to realise the class ([Dennis et al., quant-ph/0110143](https://arxiv.org/abs/quant-ph/0110143)). Exact ML decoding is #P-hard in general ([Iyer & Poulin, arXiv:1310.3235](https://arxiv.org/abs/1310.3235)), harder even than NP.

A code is called **degenerate** when it has stabilizers lighter than d. Degeneracy helps the code (more ways to be right) and hurts BP ([Part 7.6](07_belief_propagation.md#76-why-bp-fails-on-quantum-codes)): BP sees two equally good, symmetric answers and splits its belief between them.

## 3.6 Noise models, from simplest to real

| model | what fails | decoder sees |
| --- | --- | --- |
| code capacity | data qubits only, once; checks are perfect | one syndrome, matrix H |
| phenomenological | data qubits each round, plus each measurement flips with probability q | syndromes over T rounds; H stretched in time |
| circuit-level | every gate, idle, reset and measurement in the extraction circuit | a detector error model (below) |

Typical depolarising code-capacity model: each qubit suffers X, Y or Z with probability p/3 each. Thresholds quoted in the literature depend strongly on which row of this table was used, so always check before comparing numbers.

## 3.7 Detectors and the detector error model

In circuit-level noise the raw syndrome is not what the decoder reads. A **detector** is a parity of measurement outcomes that is deterministic without noise, typically the same check compared between round t and t − 1. A **detector error model (DEM)** lists every independent fault mechanism j with its probability pⱼ, the detectors it flips and the logical observables it flips ([Gidney, Stim, arXiv:2103.02202](https://arxiv.org/abs/2103.02202); [DEM file format](https://github.com/quantumlib/Stim/blob/main/doc/file_format_dem_detector_error_model.md)).

Write the DEM as a check matrix H\_DEM (detectors × mechanisms) and an observable matrix L (observables × mechanisms). Decoding is again

$$
\text{find } f \in \mathbb{F}_2^{m} \text{ with } H_{\text{DEM}}\, f = \text{detectors}, \text{ minimising } \textstyle\sum_j f_j \log\frac{1-p_j}{p_j}; \;\; \text{output } Lf
$$

This is the form every modern decoder library consumes (PyMatching, ldpc, Tesseract, MWPF, Relay-BP), and it is why qdec builds everything on the DEM. A mechanism that flips at most two detectors is an *edge*; one that flips three or more is a *hyperedge*. Whether hyperedges exist decides whether matching applies ([Part 5](05_matching.md)).

A lecture-notes treatment of 3.1–3.5 with figures: [Dan Browne, *Topological Codes and Quantum Computation*, Innsbruck 2014, Part 1](https://sites.google.com/site/danbrowneucl/lectures-on-topological-codes-and-quantum-computation).

---

[← Part 2](02_classical_codes.md) | [Part 4 →](04_lookup.md)
