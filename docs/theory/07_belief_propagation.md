# Part 7: Belief propagation

Belief propagation lets every bit and every check exchange probability messages along the Tanner graph until each bit has an estimate of how likely it is to be flipped. It is exact on graphs without cycles, linear-time per iteration, works on any H, and fails on quantum codes because of degeneracy and short cycles.

## 7.1 Idea: the gossip picture

Each bit (variable node) holds a prior belief: "I am flipped with probability pᵢ." Each check knows its own syndrome bit. In each round, every check tells each neighbouring bit: "given what your *other* neighbours told me, and my syndrome, here is how likely you are to be flipped." Each bit combines its prior with what all checks *except the recipient* said, and replies. The "except the recipient" rule (extrinsic information) stops a bit from hearing its own opinion echoed back. IBM's Relay-BP explainer uses a similar who-did-it gossip analogy ([IBM blog](https://www.ibm.com/quantum/blog/relay-bp-error-correction-decoder)).

## 7.2 Where it comes from

Pearl introduced belief propagation for Bayesian networks (*Probabilistic Reasoning in Intelligent Systems*, 1988). Gallager had already used it for LDPC codes in 1962. Kschischang, Frey and Loeliger unified both as the **sum-product algorithm on factor graphs** ([IEEE Trans. Inf. Theory 47(2):498, 2001](https://doi.org/10.1109/18.910572)), whose figures are a good introduction to message passing.

## 7.3 Derivation in LLR form

The target is the bit-wise marginal P(eᵢ | s). The joint distribution factorises:

$$
P(e \mid s) \;\propto\; \prod_{i=1}^{n} P(e_i) \prod_{j=1}^{m} \mathbb{1}\!\left[\textstyle\bigoplus_{i \in N(j)} e_i = s_j\right]
$$

Work in log-likelihood ratios, λ = log(P(0)/P(1)); positive means "probably not flipped". The prior is λᵢ = log((1−pᵢ)/pᵢ), the same weight as in [Part 2.3](02_classical_codes.md#23-what-best-guess-means-map-and-ml).

**Variable to check.** Bit i sends check j its prior plus everything from its other checks (independent evidence adds in log space):

$$
\mu_{i\to j} = \lambda_i + \sum_{j' \in N(i)\setminus j} \nu_{j'\to i}
$$

**Check to variable.** Check j needs the parity of its other bits to equal sⱼ. For independent bits, the parity has a closed form: if each bit is 1 with probability qₖ, then P(parity = 1) = ½(1 − ∏(1 − 2qₖ)). Writing 1 − 2q = tanh(μ/2) gives the **tanh rule**:

$$
\nu_{j\to i} = (-1)^{s_j}\; 2\,\operatorname{artanh}\!\left( \prod_{i' \in N(j)\setminus i} \tanh\frac{\mu_{i'\to j}}{2} \right)
$$

The (−1)^{sⱼ} flips the sign when the check fired: then bit i must disagree with the parity of the rest.

**Decision.** After each iteration, sum everything at the bit:

$$
\Lambda_i = \lambda_i + \sum_{j \in N(i)} \nu_{j\to i}, \qquad \hat e_i = \mathbb{1}[\Lambda_i < 0]
$$

Stop as soon as Hê = s (converged) or after a maximum number of iterations (failed).

**Why it is exact on trees.** On a cycle-free graph, the messages arriving at bit i come from disjoint subtrees, so they really are independent, and Λᵢ equals the true log-marginal after diameter-many iterations. On graphs with cycles, messages eventually loop back and are counted twice; BP then becomes "loopy BP", an approximation that works well when cycles are long.

## 7.4 Min-sum: the hardware version

For large |μ|, artanh(∏ tanh) is dominated by the smallest term. Replacing it gives **min-sum**:

$$
\nu_{j\to i} \approx \alpha \,(-1)^{s_j} \prod_{i'} \operatorname{sign}(\mu_{i'\to j}) \cdot \min_{i'} |\mu_{i'\to j}|
$$

Min-sum overestimates confidence, so a scaling factor α < 1 (typically 0.6–0.9) shrinks it back ([Chen & Fossorier, IEEE Trans. Commun. 50(3), 2002](https://doi.org/10.1109/26.990903)). It needs only comparisons and additions, which is why FPGA decoders use it. The ldpc package (2.4.1) also defaults to min-sum but with α = 1, so the scaling has to be set by hand; qdec's own BP uses α = 0.625.

**Schedules.** *Flooding* updates all checks, then all bits. *Serial* (layered) updates one check at a time, using fresh messages immediately; it typically converges in about half the iterations.

## 7.5 Pseudocode

```
BP_DECODE(H, s, p, max_iter, alpha):
    lam[i] = log((1-p[i]) / p[i])                         # priors
    mu[i->j] = lam[i] for every edge (i,j) of H
    for it in 1..max_iter:
        for each check j:                                 # check -> variable
            for each i in N(j):
                others = [mu[k->j] for k in N(j) if k != i]
                sgn = (-1)^s[j] * product(sign(x) for x in others)
                nu[j->i] = alpha * sgn * min(|x| for x in others)   # min-sum
        for each bit i:                                   # variable -> check
            Lam[i] = lam[i] + sum(nu[j->i] for j in N(i))
            for each j in N(i):
                mu[i->j] = Lam[i] - nu[j->i]              # extrinsic: drop j's own message
        e_hat = [1 if Lam[i] < 0 else 0 for i]
        if H e_hat == s: return e_hat, Lam, CONVERGED, it
    return e_hat, Lam, FAILED, max_iter
```

Cost per iteration: O(number of edges) = O(n · column weight). Fully parallel across nodes.

## 7.6 Why BP fails on quantum codes

Poulin and Chung identified the core problems in 2008 ([arXiv:0801.1241](https://arxiv.org/abs/0801.1241)):

1. **Unavoidable 4-cycles.** For a CSS code, HₓH\_zᵀ = 0 means every X-check overlaps every Z-check on an even number of qubits. In the joint (non-CSS-split) graph that creates many 4-cycles, which break the independence BP assumes.
2. **Degeneracy and symmetric splits.** Take a weight-2 stabilizer Z₁Z₂ and a syndrome caused by a single Z on qubit 1. The error Z₂ gives the same syndrome and is equally likely. BP is symmetric under swapping the two qubits, so its marginals for both settle near 1/2. Thresholding gives either both flipped or neither, and neither satisfies Hê = s. BP oscillates and never converges, even though either answer would be correct.
3. **Trapping sets.** Raveendran and Vasić classified small subgraphs on which BP gets stuck, and showed that in quantum codes some arise *because* of degeneracy (symmetric stabilizer trapping sets), not just short cycles ([Quantum 5, 562, 2021; arXiv:2012.15297](https://arxiv.org/abs/2012.15297)). That is a likely reason for our measured result that the bivariate-bicycle codes have no 4-cycles yet BP still fails on them.

On classical LDPC codes BP works very well; on quantum LDPC codes plain BP has poor accuracy and often no threshold. Everything in [Part 8](08_bp_post_processing.md) is a repair for this.

## 7.7 BP variants that work on the graph itself

- **Quaternary BP (BP4):** messages over {I, X, Y, Z} instead of bits, so Y correlations are kept ([Babar et al., "Fifteen years of quantum LDPC coding", IEEE Access 2015](https://doi.org/10.1109/ACCESS.2015.2503267)).
- **Memory BP (MBP):** each bit keeps a fraction of its previous belief, which damps oscillation and breaks symmetry; Kuo and Lai also show it can exploit degeneracy ([arXiv:2104.13659](https://arxiv.org/abs/2104.13659)).
- **Random perturbation / guided decimation:** when BP fails, nudge the priors, or freeze the most reliable bits, and rerun ([Poulin & Chung](https://arxiv.org/abs/0801.1241); [Yao et al., arXiv:2312.10950](https://arxiv.org/abs/2312.10950)).
- **Relay-BP:** a chain of memory-BP runs whose memory strengths are random and may be *negative*, each run seeded with the previous run's beliefs, collecting several valid solutions and keeping the lightest. The paper reports that it beats BP+OSD-CS on bivariate-bicycle circuit noise and is comparable to matching on the surface code, while staying a pure message-passing algorithm suitable for FPGAs ([Müller et al., arXiv:2506.01779](https://arxiv.org/abs/2506.01779); FPGA version at 24 ns per iteration: [Maurer et al., arXiv:2510.21600](https://arxiv.org/abs/2510.21600)).

---

[← Part 6](06_union_find.md) | [Part 8 →](08_bp_post_processing.md)
