"""
Tests for qdec/circuits.py and qdec/dem.py.

What these tests are FOR: the memory circuits we write must be *correct
experiments* (silent when there is no noise, right numbers of detectors and
observables), keep the code's distance when the gate order is hook-safe, and
our DEM reading must give a graph for surface codes and a hypergraph for BB codes.
"""

import numpy as np
import pytest
import stim

from qdec.circuits import circuit_distance, circuit_stats, cnot_layers, memory_circuit
from qdec.dem import DecodingProblem, MatchingGraph, fault_degree_histogram, parse_dem
from qdec.families import bb, repetition, shor, steane, surface_rotated, surface_unrotated, toric

CSS = [repetition(5), shor(), steane(), surface_rotated(3), surface_rotated(5), surface_unrotated(3),
       toric(4), bb("bb72"), bb("gross")]


@pytest.mark.parametrize("code", CSS, ids=lambda c: c.name)
@pytest.mark.parametrize("basis", ["Z", "X"])
def test_noiseless_circuit_is_silent(code, basis):
    if code.info["family"] == "repetition" and basis == "X":
        pytest.skip("repetition code has no X checks / X logical readout")
    c = memory_circuit(code, rounds=3, p=0.0, basis=basis)
    s = c.compile_detector_sampler().sample(64, append_observables=True)
    assert not s.any()


@pytest.mark.parametrize("code", CSS, ids=lambda c: c.name)
def test_counts(code):
    r = 3
    c = memory_circuit(code, rounds=r, p=0.0, basis="Z")
    mx, mz = code.HX.shape[0], code.HZ.shape[0]
    assert c.num_observables == code.k
    assert c.num_detectors == mz * r + mx * (r - 1) + mz          # Z every round, X from round 2, final Z
    assert circuit_stats(c)["CX"] == r * int(code.HX.sum() + code.HZ.sum())


@pytest.mark.parametrize("code", [surface_rotated(3), toric(4), bb("gross")], ids=lambda c: c.name)
def test_layers_never_reuse_a_qubit(code):
    for kind in "XZ":
        for layer in cnot_layers(code, kind):
            qs = [q for _, q in layer]
            rs = [r for r, _ in layer]
            assert len(set(qs)) == len(qs) and len(set(rs)) == len(rs)


def test_gross_layers_are_one_per_polynomial_term():
    """Translation invariance: each of the 6 terms of A, B is exactly one full CNOT layer of 72 gates."""
    g = bb("gross")
    for kind in "XZ":
        L = cnot_layers(g, kind)
        assert len(L) == 6 and all(len(layer) == 72 for layer in L)


@pytest.mark.parametrize("d", [3, 5])
def test_hook_safe_order_keeps_distance_plain_order_loses_it(d):
    code = surface_rotated(d)
    for basis in "ZX":
        assert circuit_distance(memory_circuit(code, 3, 0.001, basis)) == d
    assert circuit_distance(memory_circuit(code, 3, 0.001, "X", order="plain")) < d


def test_surface_dem_is_graphlike_after_decomposition():
    c = memory_circuit(surface_rotated(5), 3, 0.001)
    dem = c.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    assert max(fault_degree_histogram(dem, use_parts=True)) <= 2
    assert MatchingGraph(dem).dropped == 0


def _most_flags_per_fault(code, basis, rounds=3):
    """Most detectors one fault flips: (X checks alone, Z checks alone, both together)."""
    dem = memory_circuit(code, rounds, 0.003, basis).flattened().detector_error_model()
    # memory_circuit writes detectors round by round, X checks before Z checks. Round 1 and the
    # final readout only have the checks of the memory basis (the others are random there).
    mx, mz = code.HX.shape[0], code.HZ.shape[0]
    ends = "Z" * mz if basis == "Z" else "X" * mx
    kind = ends + ("X" * mx + "Z" * mz) * (rounds - 1) + ends
    assert len(kind) == dem.num_detectors
    faults = [[kind[t.val] for t in e.targets_copy() if t.is_relative_detector_id()]
              for e in dem if e.type == "error"]
    return max(f.count("X") for f in faults), max(f.count("Z") for f in faults), max(map(len, faults))


@pytest.mark.parametrize("code", [shor(), surface_rotated(3), surface_rotated(5), surface_unrotated(3), toric(4)],
                         ids=lambda c: c.name)
@pytest.mark.parametrize("basis", ["Z", "X"])
def test_matching_codes_flag_two_per_check_type_and_four_together(code, basis):
    """The table in docs/theory/05_matching.md, section 5.8: why matching needs faults to be split."""
    assert max(code.HX.sum(0).max(), code.HZ.sum(0).max()) == 2         # data-only errors: read it off H
    assert _most_flags_per_fault(code, basis) == (2, 2, 4)              # circuit noise: read it off the DEM


def test_gross_dem_is_a_hypergraph():
    c = memory_circuit(bb("gross"), 2, 0.001)
    dem = c.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    hist = fault_degree_histogram(dem)
    assert max(hist) >= 3 and sum(v for k, v in hist.items() if k >= 3) > sum(v for k, v in hist.items() if k <= 2)
    with pytest.raises(ValueError):
        c.detector_error_model(decompose_errors=True)


def test_decoding_problem_matches_dem():
    c = memory_circuit(surface_rotated(3), 2, 0.002)
    dem = c.detector_error_model(approximate_disjoint_errors=True)
    pb = DecodingProblem.from_dem(dem)
    faults, nd, no, _ = parse_dem(dem)
    assert pb.H.shape == (nd, len(faults)) and pb.L.shape == (no, len(faults))
    assert np.allclose(pb.priors, [f.p for f in faults])


@pytest.mark.parametrize("lines", [["error(0.1) D0 D1", "error(0.2) D0 D1 L0"],
                                   ["error(0.2) D0 D1 L0", "error(0.1) D0 D1"]], ids=["likelier last", "likelier first"])
def test_matching_graph_merges_parallel_edges(lines):
    """Two faults with the same flags become one edge: probabilities combine, the likelier fault gives the observable."""
    g = MatchingGraph(stim.DetectorErrorModel("\n".join(lines)))
    p, mask, weight = g.edges[(0, 1)]
    assert len(g.edges) == 1 and mask == 1
    assert p == pytest.approx(0.1 * 0.8 + 0.2 * 0.9)                    # exactly one of the two happened
    assert weight == pytest.approx(np.log((1 - p) / p))
    assert g.path_faults([0, 1]) == [lines.index("error(0.2) D0 D1 L0")]


def test_matching_graph_counts_faults_it_cannot_use():
    """A fault with 3+ flags is dropped and counted, unless Stim has split it into pieces with '^'."""
    whole = MatchingGraph(stim.DetectorErrorModel("error(0.1) D0 D1 D2\nerror(0.1) D2"))
    assert whole.dropped == 1 and set(whole.edges) == {(2, whole.boundary)}
    split = MatchingGraph(stim.DetectorErrorModel("error(0.1) D0 D1 ^ D2"))
    assert split.dropped == 0 and set(split.edges) == {(0, 1), (2, split.boundary)}
    # a real circuit: matching without Stim's splitting would silently lose faults
    dem = memory_circuit(surface_rotated(3), 3, 0.001).flattened().detector_error_model()
    assert MatchingGraph(dem).dropped == sum(v for k, v in fault_degree_histogram(dem).items() if k > 2) > 0
