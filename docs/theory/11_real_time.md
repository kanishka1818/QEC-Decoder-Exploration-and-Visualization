# Part 11: Real-time decoding

A decoder on real hardware must keep up with the syndrome stream, about one round per microsecond on superconducting qubits, or a backlog grows without bound and the computation stalls. Speed is therefore a correctness requirement, not a convenience.

## 11.1 The backlog argument

Let r\_gen be the rate at which syndrome rounds are produced and r\_proc the rate the decoder processes them. If r\_proc < r\_gen, unprocessed data accumulate. A logical non-Clifford gate (a T gate) must wait for all earlier syndromes to be decoded before it can be applied, so each T gate waits longer than the last, and the waiting time grows exponentially in the number of T gates ([Terhal, "Quantum error correction for quantum memories", arXiv:1302.3428](https://arxiv.org/abs/1302.3428)). Memory experiments can be decoded offline; computation cannot.

## 11.2 Windowed decoding

A long experiment is never decoded at once. **Sliding-window** decoding takes a window of w rounds, decodes it, commits only the oldest part, and slides forward. **Parallel-window** decoding splits time into overlapping windows decoded simultaneously, then stitches the boundaries in a second pass, so throughput scales with the number of decoders ([Skoric, Browne, Barnes, Gillespie, Campbell, arXiv:2209.08552](https://arxiv.org/abs/2209.08552); [Tan, Zhang, Chao, Shi, Chen, arXiv:2209.09219](https://arxiv.org/abs/2209.09219)). Any decoder in these pages can be the inner decoder.

## 11.3 Hardware decoders

| decoder | platform | point |
| --- | --- | --- |
| Collision clustering (UF family) | FPGA, ASIC | [Barber et al., arXiv:2309.05558](https://arxiv.org/abs/2309.05558): MHz decoding speed for surface codes of up to 881 qubits (FPGA) and 1,057 qubits (ASIC) |
| Sparse blossom with streaming | CPU | Google ran real-time decoding of its below-threshold surface code at distance 5 with about 63 µs latency ([arXiv:2408.13687](https://arxiv.org/abs/2408.13687)) |
| Relay-BP | FPGA | 24 ns per BP iteration on the $[[144,12,12]]$ gross code ([Maurer et al., arXiv:2510.21600](https://arxiv.org/abs/2510.21600)) |
| AlphaQubit 2 | GPU / accelerator | under 1 µs per cycle up to d = 11 ([arXiv:2512.07737](https://arxiv.org/abs/2512.07737)) |

For a review focused on the surface code that compares speed and accuracy across these families, see [deMarti iOlius, Fuentes, Orús, Crespo, Etxezarreta Martinez, "Decoding algorithms for surface codes", arXiv:2307.14989](https://arxiv.org/abs/2307.14989).

---

[← Part 10](10_neural.md) | [Part 12 →](12_which_decoder.md)
