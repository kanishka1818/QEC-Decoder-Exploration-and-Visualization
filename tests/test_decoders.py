"""
Tests for qdec/decoders.py.

What these tests are FOR: our from-scratch decoders are checked against the
established ones (PyMatching, ldpc) on the same shots, and against exact
answers on problems small enough to enumerate.
"""

import sys
from types import SimpleNamespace

import numpy as np
import pytest
import stim

from qdec.circuits import memory_circuit
from qdec.decoders import BPOSDDecoder, LookupDecoder, MWPMDecoder, sinter_decoders
from qdec.dem import DecodingProblem, MatchingGraph
from qdec.families import bb, five_qubit, steane, surface_rotated, toric


def _cc(code, p):
    LX, LZ = code.logicals()
    return DecodingProblem.code_capacity(code.HZ, LZ[:, code.n:], p)


def test_lookup_fixes_every_single_error_steane():
    code = steane()
    pb = _cc(code, 0.01)
    dec = LookupDecoder(pb, max_weight=1)
    assert len(dec) == 8                                   # 7 single errors + no error, all distinct
    for q in range(code.n):
        e = np.zeros(code.n, np.uint8); e[q] = 1
        s = (pb.H.astype(int) @ e) % 2
        assert np.array_equal(dec.decode(s), (pb.L.astype(int) @ e) % 2)


@pytest.mark.parametrize("d,p,shots", [(3, 0.005, 1500), (5, 0.005, 400)])
def test_mwpm_agrees_with_pymatching(d, p, shots):
    pymatching = pytest.importorskip("pymatching")
    c = memory_circuit(surface_rotated(d), d, p)
    dem = c.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    ours = MWPMDecoder(MatchingGraph(dem))
    pm = pymatching.Matching.from_detector_error_model(dem)
    det, obs = c.compile_detector_sampler(seed=7).sample(shots, separate_observables=True)
    pred = np.array([ours.decode(s) & 1 for s in det])
    assert np.mean(pred == pm.decode_batch(det)[:, 0]) >= 0.995


def test_mwpm_exact_dp_and_ilp_agree():
    """The bitmask DP and the integer program must find equally good matchings."""
    c = memory_circuit(surface_rotated(5), 5, 0.006)
    dem = c.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    g = MatchingGraph(dem)
    a, b = MWPMDecoder(g, max_exact=30), MWPMDecoder(g, max_exact=0)    # b always uses the ILP
    det = c.compile_detector_sampler(seed=3).sample(150)
    for s in det:
        if 0 < s.sum() <= 14:
            a.decode(s); b.decode(s)
            cost = lambda d: sum(d._dijkstra(u, {v})[v][0] for u, v in d.last_matching)
            assert abs(cost(a) - cost(b)) < 1e-6


def test_bposd_reproduces_syndrome_and_beats_or_matches_ldpc():
    ldpc = pytest.importorskip("ldpc")
    code = bb("gross")
    p = 0.05
    pb = _cc(code, p)
    ours = BPOSDDecoder(pb, osd_order=6)
    lib = ldpc.BpOsdDecoder(code.HZ, error_rate=p, max_iter=50, bp_method="minimum_sum",
                            ms_scaling_factor=0.625, osd_method="osd_cs", osd_order=6)
    rng = np.random.default_rng(11)
    fo = fl = 0
    for _ in range(600):
        e = (rng.random(code.n) < p).astype(np.uint8)
        s = (pb.H.astype(int) @ e) % 2
        corr = ours.decode_error(s)
        assert np.array_equal((pb.H.astype(int) @ corr) % 2, s)       # OSD always explains the syndrome
        true = (pb.L.astype(int) @ e) % 2
        fo += np.any((pb.L.astype(int) @ corr) % 2 != true)
        fl += np.any((pb.L.astype(int) @ lib.decode(s.astype(np.uint8))) % 2 != true)
    assert fo <= fl * 1.3 + 5                                          # within noise of ldpc, or better


def test_lookup_on_non_css_five_qubit_code():
    """Our lookup works on the full symplectic picture too: every single Pauli error is fixed."""
    code = five_qubit()
    n = code.n
    # faults = X, Z, Y on each qubit; detectors = the 4 generators; observables = the 2 logicals
    cols, obs = [], []
    LX, LZ = code.logicals()
    from qdec.core import symplectic_product
    for q in range(n):
        for ex, ez in [(1, 0), (0, 1), (1, 1)]:
            v = np.zeros(2 * n, np.uint8); v[q] = ex; v[n + q] = ez
            cols.append(code.syndrome(v[:n], v[n:]))
            obs.append(symplectic_product(np.vstack([LX, LZ]), v, n)[:, 0])
    pb = DecodingProblem(np.array(cols).T, np.array(obs).T, np.full(len(cols), 0.01), {})
    dec = LookupDecoder(pb, max_weight=1)
    assert len(dec) == 16                                             # perfect code: all 16 syndromes
    for j in range(len(cols)):
        assert np.array_equal(dec.decode(pb.H[:, j]), pb.L[:, j])


def test_sinter_adapters_run():
    """sinter.collect runs both of our decoders in a worker process."""
    sinter = pytest.importorskip("sinter")
    c = memory_circuit(surface_rotated(3), 3, 0.004)
    stats = sinter.collect(num_workers=1, tasks=[sinter.Task(circuit=c, json_metadata={"d": 3})],
                           decoders=["own_mwpm", "own_bposd"], custom_decoders=sinter_decoders(), max_shots=300)
    assert {s.decoder for s in stats} == {"own_mwpm", "own_bposd"}
    assert all(s.shots >= 300 for s in stats)


@pytest.mark.parametrize("name", ["own_mwpm", "own_bposd"])
def test_sinter_adapters_give_the_decoders_own_answers(name):
    """Sinter packs 8 shots' bits per byte; packing must not change any answer (toric: 2 observables)."""
    pytest.importorskip("sinter")
    c = memory_circuit(toric(4), 2, 0.004).flattened()
    dem = c.detector_error_model(decompose_errors=True)
    det, _ = c.compile_detector_sampler(seed=9).sample(100, separate_observables=True)
    if name == "own_mwpm":
        d = MWPMDecoder(MatchingGraph(dem))
        want = [[(m >> k) & 1 for k in range(2)] for m in map(d.decode, det)]
    else:
        d = BPOSDDecoder(DecodingProblem.from_dem(dem), osd_order=4)      # 4 = the adapter's default
        want = [d.decode(s) for s in det]
    compiled = sinter_decoders()[name].compile_decoder_for_dem(dem=dem)
    packed = compiled.decode_shots_bit_packed(
        bit_packed_detection_event_data=np.packbits(det, axis=1, bitorder="little"))
    got = np.unpackbits(packed, axis=1, bitorder="little")[:, :2]
    assert np.array_equal(got, want) and got.any()


@pytest.mark.parametrize("code", [surface_rotated(3), steane(), toric(4)], ids=lambda c: c.name)
def test_bposd_under_circuit_noise_matches_ldpc(code):
    """Circuit noise gives every fault its own probability, which uses a separate BP loop (_bp_weighted)."""
    ldpc = pytest.importorskip("ldpc")
    c = memory_circuit(code, 3, 0.003).flattened()
    pb = DecodingProblem.from_dem(c.detector_error_model())
    assert not np.allclose(pb.priors, pb.priors[0])                    # otherwise the plain BP loop would run
    H, L = pb.H.astype(int), pb.L.astype(int)
    kw = dict(error_channel=[float(p) for p in pb.priors], max_iter=50, bp_method="minimum_sum",
              ms_scaling_factor=0.625)
    ours = BPOSDDecoder(pb, osd_order=4)
    lib_bp = ldpc.BpDecoder(pb.H.astype(np.uint8), **kw)
    lib = ldpc.BpOsdDecoder(pb.H.astype(np.uint8), osd_method="osd_cs", osd_order=4, **kw)
    det, obs = c.compile_detector_sampler(seed=5).sample(6000, separate_observables=True)
    lit = np.flatnonzero(det.any(axis=1))[:300]                        # silent shots test nothing
    same = fo = fl = 0
    for s, o in zip(det[lit].astype(np.uint8), obs[lit]):
        e = ours.decode_error(s)
        assert np.array_equal((H @ e) % 2, s)                          # always explains the syndrome
        bp = ours.last["bp"]
        guess = lib_bp.decode(s)
        same += np.array_equal(bp.correction, guess) and bp.converged == bool(lib_bp.converge)
        fo += np.any((L @ e) % 2 != o)
        fl += np.any((L @ lib.decode(s)) % 2 != o)
    assert ours.osd_calls > 0                                          # the OSD branch really ran
    assert same >= 0.99 * len(lit)                                     # identical in practice; 1% for rounding ties
    assert fo <= fl * 1.3 + 5                                          # within noise of ldpc, or better


# A path  boundary - D0 - D1 - D2 - boundary  with weights 1.1, 1.0, 1.0, 3.0 and all three detectors lit.
# Best: D0-boundary and D1-D2, weight 2.1. Greedy takes D0-D1 first (1.0) and must then pay 3.0 for D2.
def _greedy_trap():
    dem = "\n".join(f"error({1 / (1 + np.exp(w))}) {t}"
                    for w, t in [(1.1, "D0 L0"), (1.0, "D0 D1"), (1.0, "D1 D2"), (3.0, "D2")])
    return MatchingGraph(stim.DetectorErrorModel(dem))


@pytest.mark.parametrize("why", ["scipy missing", "solver fails"])
def test_mwpm_greedy_fallback_is_valid_counted_and_not_exact(why, monkeypatch):
    weight = lambda d: sum(d._dijkstra(u, {v})[v][0] for u, v in d.last_matching)
    exact, dec = MWPMDecoder(_greedy_trap(), max_exact=0), MWPMDecoder(_greedy_trap(), max_exact=0)
    assert exact.decode([1, 1, 1]) == 1 and weight(exact) == pytest.approx(2.1)
    assert exact.greedy_calls == 0

    if why == "scipy missing":
        monkeypatch.setitem(sys.modules, "scipy.optimize", None)       # makes the import fail
    else:
        import scipy.optimize
        monkeypatch.setattr(scipy.optimize, "milp", lambda *a, **k: SimpleNamespace(success=False))
    assert dec.decode([1, 1, 1]) == 0                                  # a different, worse answer
    assert dec.greedy_calls == 1 and weight(dec) == pytest.approx(4.0)
    used = sorted(v for pair in dec.last_matching for v in pair if v != dec.g.boundary)
    assert used == [0, 1, 2]                                           # still every lit detector exactly once
