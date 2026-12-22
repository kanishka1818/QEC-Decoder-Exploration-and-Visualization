# Part 2: Classical coding theory

Decoding a linear code means solving He = s for the most likely e; there are exponentially many solutions, and finding the best one is NP-hard in general. Every quantum decoder inherits this structure, so it is worth learning on bits first.

## 2.1 Linear codes

A binary **linear code** C is a k-dimensional subspace of GF(2)ⁿ. Two matrices describe it:

- the **generator** G (k × n): codewords are c = mG for message m;
- the **parity-check** H ((n−k) × n): C = { c : Hc = 0 }.

They satisfy G Hᵀ = 0. The **distance** d is the smallest weight of a non-zero codeword. A code with distance d detects up to d − 1 flips and corrects up to t = ⌊(d − 1)/2⌋. The repetition code is [3, 1, 3]; the [7, 4, 3] **Hamming code** has

$$
H_{\text{Ham}} = \begin{pmatrix} 0&0&0&1&1&1&1 \\ 0&1&1&0&0&1&1 \\ 1&0&1&0&1&0&1 \end{pmatrix}
$$

Column j is j written in binary, so the syndrome of a single flip at position j *is* the number j. That is the most elegant lookup decoder there is ([Hamming 1950, Bell Syst. Tech. J. 29, 147](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x)).

## 2.2 Syndromes and cosets

Receive r = c + e. Then s = Hr = Hc + He = He: the syndrome sees only the error. All errors with the same syndrome form a **coset** e₀ + C, which has 2ᵏ members. The decoder must choose one member. Choosing the wrong one adds a non-zero codeword to the data, which is a logical error.

There are 2^(n−k) syndromes, hence 2^(n−k) cosets. For the Hamming code, 8 cosets of 16 words each partition all 128 vectors.

## 2.3 What "best guess" means: MAP and ML

With bits flipping independently at rate p < 1/2, the probability of an error depends only on its weight:

$$
P(e) = p^{\mathrm{wt}(e)} (1-p)^{\,n-\mathrm{wt}(e)} = (1-p)^n \left(\frac{p}{1-p}\right)^{\mathrm{wt}(e)}
$$

Since p/(1−p) < 1, the most probable error is the **lightest** one in the coset, called the **coset leader**. This is minimum-distance decoding. Two variants matter later:

- **Block-wise MAP**: maximise P(e | s) over whole vectors. Equals minimum weight under the model above.
- **Bit-wise MAP**: for each bit separately, decide whether P(eᵢ = 1 | s) > 1/2. This is what belief propagation approximates ([Part 7](07_belief_propagation.md)). The bit-wise answers can contradict each other and fail to satisfy He = s.

With non-uniform probabilities pᵢ, take logs: maximising P(e) means minimising a weighted sum,

$$
\hat e = \arg\min_{He=s} \sum_i e_i\, w_i, \qquad w_i = \log\frac{1-p_i}{p_i}
$$

Those weights wᵢ are the edge weights in matching ([Part 5](05_matching.md)) and the priors in BP ([Part 7](07_belief_propagation.md)). Remember this formula: it reappears in almost every part.

## 2.4 Why decoding is hard

Berlekamp, McEliece and van Tilborg proved that, for a general H, deciding whether an error of weight ≤ w with syndrome s exists is NP-complete ([IEEE Trans. Inf. Theory 24(3):384, 1978](https://doi.org/10.1109/TIT.1978.1055873)). So a universal fast exact decoder is not expected. Every practical decoder therefore exploits structure: small size (lookup), graph shape (matching, union-find), sparsity (belief propagation), or local geometry (tensor networks).

## 2.5 Tanner graphs and LDPC codes

Draw H as a bipartite graph: one **variable node** per column (bit), one **check node** per row, an edge where H has a 1. This is the **Tanner graph** ([Tanner 1981, IEEE Trans. Inf. Theory 27(5):533](https://doi.org/10.1109/TIT.1981.1056404)).

- **Column weight** = degree of a variable node = how many checks see that bit.
- **Row weight** = degree of a check node.
- A **cycle** is a closed path; its length is even. The shortest cycle length is the **girth**. A 4-cycle appears when two columns share two rows.

A code is **LDPC** (low-density parity-check) when row and column weights stay bounded as n grows. Gallager introduced LDPC codes and the message-passing decoder in 1962 ([Gallager, IRE Trans. Inf. Theory 8(1):21](https://doi.org/10.1109/TIT.1962.1057683)); they were forgotten until MacKay and Neal rediscovered them ([Electronics Letters 32(18), 1996](https://doi.org/10.1049/el:19961141)). Today they run in Wi-Fi, 5G and many storage devices.

Two Tanner-graph facts drive the whole "which decoder for which code" question:

1. **Column weight ≤ 2** means every bit touches at most two checks. A flipped bit then lights up at most two alarms, so the error can be drawn as an *edge* between two alarm nodes. Decoding becomes a graph problem: matching ([Part 5](05_matching.md)).
2. **Short cycles** make the messages in belief propagation echo back to their sender, which breaks BP's independence assumption ([Part 7.6](07_belief_propagation.md#76-why-bp-fails-on-quantum-codes)).

## 2.6 Where to read more

- MacKay, *Information Theory, Inference, and Learning Algorithms*, Cambridge 2003, chapters 1, 13 and 47, free at [inference.org.uk/mackay/itila](https://www.inference.org.uk/mackay/itila/). Chapter 1 opens with the same repetition code.
- Richardson and Urbanke, *Modern Coding Theory*, Cambridge 2008: the full theory of LDPC codes and density evolution.

---

[← Part 1](01_repetition_code.md) | [Part 3 →](03_quantum_errors.md)
