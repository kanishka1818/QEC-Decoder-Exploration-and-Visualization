# Reading list and references

## Start here (in this order)

1. MacKay, *Information Theory, Inference, and Learning Algorithms*, ch. 1, 47 — [free online](https://www.inference.org.uk/mackay/itila/). Repetition codes and message passing.
2. Roffe, "Quantum error correction: an introductory guide" — [arXiv:1907.11157](https://arxiv.org/abs/1907.11157).
3. Dan Browne, *Topological Codes and Quantum Computation* lecture notes, Innsbruck 2014 — [course page with notes](https://sites.google.com/site/danbrowneucl/lectures-on-topological-codes-and-quantum-computation). Parts 1–4 cover stabilizers, the toric code and homology.
4. Fowler, Mariantoni, Martinis, Cleland, "Surface codes: towards practical large-scale quantum computation" — [arXiv:1208.0928](https://arxiv.org/abs/1208.0928).
5. deMarti iOlius et al., "Decoding algorithms for surface codes" (review) — [arXiv:2307.14989](https://arxiv.org/abs/2307.14989).
6. Roffe, White, Burton, Campbell, "Decoding across the quantum LDPC code landscape" — [arXiv:2005.07016](https://arxiv.org/abs/2005.07016).
7. [Error Correction Zoo](https://errorcorrectionzoo.org/) for any code you meet.

## Foundations

- Shannon 1948; Hamming 1950 — [doi:10.1002/j.1538-7305.1950.tb00463.x](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x)
- Gallager 1962, LDPC codes — [doi:10.1109/TIT.1962.1057683](https://doi.org/10.1109/TIT.1962.1057683)
- Berlekamp, McEliece, van Tilborg 1978, NP-completeness — [doi:10.1109/TIT.1978.1055873](https://doi.org/10.1109/TIT.1978.1055873)
- Tanner 1981 — [doi:10.1109/TIT.1981.1056404](https://doi.org/10.1109/TIT.1981.1056404)
- Shor 1995 — [doi:10.1103/PhysRevA.52.R2493](https://doi.org/10.1103/PhysRevA.52.R2493); Calderbank & Shor — [quant-ph/9512032](https://arxiv.org/abs/quant-ph/9512032); Steane — [quant-ph/9601029](https://arxiv.org/abs/quant-ph/9601029)
- Knill & Laflamme — [quant-ph/9604034](https://arxiv.org/abs/quant-ph/9604034); Gottesman thesis — [quant-ph/9705052](https://arxiv.org/abs/quant-ph/9705052); Calderbank, Rains, Shor, Sloane — [quant-ph/9608006](https://arxiv.org/abs/quant-ph/9608006)
- Kitaev — [quant-ph/9707021](https://arxiv.org/abs/quant-ph/9707021); Dennis, Kitaev, Landahl, Preskill — [quant-ph/0110143](https://arxiv.org/abs/quant-ph/0110143)
- Iyer & Poulin, hardness of degenerate decoding — [arXiv:1310.3235](https://arxiv.org/abs/1310.3235)
- Gidney, Stim — [arXiv:2103.02202](https://arxiv.org/abs/2103.02202)

## Matching and Union-Find

- Edmonds 1965 — [doi:10.4153/CJM-1965-045-4](https://doi.org/10.4153/CJM-1965-045-4); Kolmogorov, Blossom V — [doi:10.1007/s12532-009-0002-8](https://doi.org/10.1007/s12532-009-0002-8)
- Wang, Harrington, Preskill — [quant-ph/0207088](https://arxiv.org/abs/quant-ph/0207088)
- Higgott & Gidney, sparse blossom — [arXiv:2303.15933](https://arxiv.org/abs/2303.15933); Wu & Zhong, Fusion Blossom — [arXiv:2305.08307](https://arxiv.org/abs/2305.08307)
- Fowler, correlated matching — [arXiv:1310.0863](https://arxiv.org/abs/1310.0863); Delfosse, colour codes by projection — [arXiv:1308.6207](https://arxiv.org/abs/1308.6207)
- Higgott et al., belief-matching — [arXiv:2203.04948](https://arxiv.org/abs/2203.04948)
- Delfosse & Zémor, peeling — [arXiv:1703.01517](https://arxiv.org/abs/1703.01517); Delfosse & Nickerson, Union-Find — [arXiv:1709.06218](https://arxiv.org/abs/1709.06218); Huang, Newman, Brown, weighted UF — [arXiv:2004.04693](https://arxiv.org/abs/2004.04693); Delfosse, Londe, Beverland, UF for LDPC — [arXiv:2103.08049](https://arxiv.org/abs/2103.08049)

## Belief propagation and post-processing

- Kschischang, Frey, Loeliger, factor graphs — [doi:10.1109/18.910572](https://doi.org/10.1109/18.910572)
- Poulin & Chung — [arXiv:0801.1241](https://arxiv.org/abs/0801.1241); Raveendran & Vasić, trapping sets — [arXiv:2012.15297](https://arxiv.org/abs/2012.15297)
- Kuo & Lai, memory BP — [arXiv:2104.13659](https://arxiv.org/abs/2104.13659); Yao et al., guided decimation — [arXiv:2312.10950](https://arxiv.org/abs/2312.10950)
- Fossorier & Lin, OSD — [doi:10.1109/18.412683](https://doi.org/10.1109/18.412683); Panteleev & Kalachev — [arXiv:1904.02703](https://arxiv.org/abs/1904.02703)
- Hillmann et al., LSD — [arXiv:2406.18655](https://arxiv.org/abs/2406.18655); Wolanski & Barber, ambiguity clustering — [arXiv:2406.14527](https://arxiv.org/abs/2406.14527)
- Müller et al., Relay-BP — [arXiv:2506.01779](https://arxiv.org/abs/2506.01779); Ye, Wecker, Delfosse — [arXiv:2512.07057](https://arxiv.org/abs/2512.07057)

## Toward maximum likelihood

- Bravyi, Suchara, Vargo — [arXiv:1405.4883](https://arxiv.org/abs/1405.4883); Chubb — [arXiv:2101.04125](https://arxiv.org/abs/2101.04125); Duclos-Cianci & Poulin — [arXiv:1006.1362](https://arxiv.org/abs/1006.1362)
- Landahl, Anderson, Rice — [arXiv:1108.5738](https://arxiv.org/abs/1108.5738)
- MWPF — [arXiv:2508.04969](https://arxiv.org/abs/2508.04969); Tesseract — [arXiv:2503.10988](https://arxiv.org/abs/2503.10988)

## Neural and real-time

- Torlai & Melko — [arXiv:1610.04238](https://arxiv.org/abs/1610.04238); Krastanov & Jiang — [arXiv:1705.09334](https://arxiv.org/abs/1705.09334); Baireuther et al. — [arXiv:1705.07855](https://arxiv.org/abs/1705.07855); Varsamopoulos et al. — [arXiv:1705.00857](https://arxiv.org/abs/1705.00857); Chamberland & Ronagh — [arXiv:1802.06441](https://arxiv.org/abs/1802.06441); Meinerz et al. — [arXiv:2101.07285](https://arxiv.org/abs/2101.07285); Lange et al. — [arXiv:2307.01241](https://arxiv.org/abs/2307.01241)
- Bausch et al., AlphaQubit — [doi:10.1038/s41586-024-08148-8](https://doi.org/10.1038/s41586-024-08148-8); AlphaQubit 2 — [arXiv:2512.07737](https://arxiv.org/abs/2512.07737)
- Terhal, backlog — [arXiv:1302.3428](https://arxiv.org/abs/1302.3428); Skoric et al. — [arXiv:2209.08552](https://arxiv.org/abs/2209.08552); Tan et al. — [arXiv:2209.09219](https://arxiv.org/abs/2209.09219); Barber et al. — [arXiv:2309.05558](https://arxiv.org/abs/2309.05558); Google Quantum AI — [arXiv:2408.13687](https://arxiv.org/abs/2408.13687); Maurer et al. — [arXiv:2510.21600](https://arxiv.org/abs/2510.21600)

## How the references were checked

On 22 Dec 2026 every arXiv number and DOI here was looked up at arXiv or Crossref, and each one is the paper named. The main numbers were compared with the papers’ abstracts. The papers were not read in full, so check a claim in the paper itself before quoting it.
