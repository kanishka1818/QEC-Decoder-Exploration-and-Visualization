# Part 10: Neural decoders

A neural decoder learns the map syndrome → logical correction from samples, so it can absorb whatever noise the hardware really has, including correlations no hand-written model includes. AlphaQubit beat matching and tensor-network decoders on Google's real surface-code data; the open problems are training cost and speed.

## 10.1 Decoding as classification

ML decoding ([Part 3.5](03_quantum_errors.md#35-degeneracy-the-quantum-twist)) asks for argmax\_L P(L | s). That is a classification problem with 4ᵏ classes and the syndrome as input. A neural network f\_θ outputs a probability for each class and is trained by cross-entropy on simulated (or measured) pairs (s, L):

$$
\theta^\star = \arg\min_\theta \; \mathbb{E}_{(s,L)\sim \text{noise}} \big[ -\log f_\theta(L \mid s) \big]
$$

If the network is expressive enough and the data match the hardware, its minimiser is the true posterior, i.e. an ML decoder for *that* noise. That is the whole promise: no model of the noise is needed beyond the samples.

A common practical split: a fast simple decoder proposes a correction, and the network predicts only whether the result is a logical error (a binary output). This is the "high-level decoder" of [Varsamopoulos, Criger, Bertels, arXiv:1705.00857](https://arxiv.org/abs/1705.00857).

## 10.2 A short history

| year | work | architecture | point |
| --- | --- | --- | --- |
| 2017 | [Torlai & Melko, arXiv:1610.04238](https://arxiv.org/abs/1610.04238) | Boltzmann machine | learns the error distribution of the toric code |
| 2017 | [Krastanov & Jiang, arXiv:1705.09334](https://arxiv.org/abs/1705.09334) | deep feed-forward | near-optimal toric-code decoding with depolarising noise |
| 2018 | [Baireuther et al., arXiv:1705.07855](https://arxiv.org/abs/1705.07855) | recurrent (LSTM) | handles repeated rounds and correlated circuit noise |
| 2018 | [Chamberland & Ronagh, arXiv:1802.06441](https://arxiv.org/abs/1802.06441) | feed-forward and recurrent | fault-tolerant circuit-level decoding of small codes |
| 2022 | [Meinerz, Park, Trebst, arXiv:2101.07285](https://arxiv.org/abs/2101.07285) | local network + standard decoder | scales to large surface codes by learning local corrections |
| 2023 | [Lange et al., arXiv:2307.01241](https://arxiv.org/abs/2307.01241) | graph neural network | input is the detector graph itself |
| 2024 | [Bausch et al. (AlphaQubit), arXiv:2310.05900](https://arxiv.org/abs/2310.05900) | recurrent transformer | beats correlated matching and tensor networks on Google Sycamore data |

A 2025 successor, AlphaQubit 2, reports near-optimal accuracy on surface and colour codes and real-time decoding under 1 µs per cycle for the surface code up to distance 11 ([arXiv:2512.07737](https://arxiv.org/abs/2512.07737)).

## 10.3 How AlphaQubit works, in outline

Each detector becomes a token carrying its value plus soft analogue readout information. A transformer mixes information between stabilizers within a round; a recurrent state carries information across rounds; the final state predicts whether the logical observable flipped. Training is two-stage: pretrain on large amounts of simulated data from a noise model fitted to the device, then fine-tune on a smaller amount of real experimental data. The Nature paper has diagrams of the architecture ([Bausch et al., Nature 635:834, 2024](https://doi.org/10.1038/s41586-024-08148-8)).

## 10.4 Pseudocode: training a small syndrome classifier

```
TRAIN_NEURAL_DECODER(circuit, steps):
    sampler = circuit.compile_detector_sampler()      # e.g. Stim
    model = MLP(in=num_detectors, out=num_observables)
    for step in 1..steps:
        det, obs = sampler.sample(batch, separate_observables=True)
        logits = model(det)
        loss = binary_cross_entropy(logits, obs)
        loss.backward(); optimiser.step()
    return model

DECODE(det): return model(det) > 0                     # predicted observable flips
```

This is a starting point for d = 3; we have not trained it yet. The difficulty is scaling: the number of syndromes grows as 2^(number of detectors), and the rare failing syndromes are the ones that matter.

## 10.5 Limits

- **Data.** Logical errors are rare below threshold, so the informative samples are rare. Training cost grows quickly with distance.
- **Speed.** The first AlphaQubit was too slow for real time; AlphaQubit 2 reports under 1 µs per cycle, but on dedicated accelerators.
- **Generalisation.** A network trained at one distance or noise level may not transfer; local and graph-based architectures (CNN, GNN) are the response.
- **Trust.** A learned decoder gives no certificate. Comparing it against tensor-network or exact references, as AlphaQubit did, is how its quality is shown.

---

[← Part 9](09_maximum_likelihood.md) | [Part 11 →](11_real_time.md)
