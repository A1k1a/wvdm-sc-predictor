"""JP01–10. Post-solve tests, including an independent finite enumeration."""
from collections import Counter
from dataclasses import replace
from fractions import Fraction as Q
import json
import os
from pathlib import Path

import pytest

from evaluation import phase_audit as a

ARCHIVE = json.loads((a.ROOT/"phase_checks.json").read_text())
PAGE = """7.1 XY
Space group A (127)    Allen-Dynes Tc [K] 35
Source database fake    ωlog [meV] 2.10
MC3D entry mc3d-12    λ 1.32
Structure confirmed true [1]
Category known-exp-structure
Experimental Tc [K] 1.2-2.3 [1, 2]
"""


def test_ranges_categories_and_source_guard(tmp_path):
    row = a.parse_page(18, PAGE)
    assert row.confirmed and row.group == 127 and row.target == (Q("1.2"), Q("2.3"))
    assert row.energy_mev == Q("2.1") and row.weight == Q("1.32")
    assert a.parse_page(18, PAGE.replace("1.2-2.3 [1, 2]", "-")).target is None
    assert a.parse_page(18, PAGE.replace("known-exp-structure", "known-comp")).target is None
    assert a.parse_page(18, PAGE.replace("1.2-2.3", "0.0")).target == (0, 0)
    for bad in ["2.3-1.2", "1.2 - 2.3", "1.2-2.3-3.4"]:
        with pytest.raises(ValueError):
            a.parse_page(18, PAGE.replace("1.2-2.3", bad))
    f = tmp_path/"source"
    f.write_text(PAGE)
    with pytest.raises(ValueError, match="revision"):
        a.dataset(f)


def test_dominance_limit_and_chain_guards():
    x = a.parse_page(18, PAGE)
    y = replace(x, page=19, target=(Q(3), Q(4)))
    z = replace(x, page=20, target=(Q(5), Q(5)))
    assert a.partition([x, y, z], 0)["minimum_misses"] == 2
    assert a.partition([x, y, z], 2)["minimum_misses"] == 0
    assert a.ratio(z, x, 0) is None
    # Raising the second energy reverses the order in the tail.
    assert a.ratio(x, replace(y, energy_mev=3*x.energy_mev), 0) == Q(10, 23)**2
    with pytest.raises(ValueError, match="Duplicate"):
        a.partition([x, x], 0)
    with pytest.raises(ValueError, match="Negative"):
        a.partition([x, y], -1)
    with pytest.raises(ArithmeticError, match="transitivity"):
        a.cover({1: {2}, 2: {3}, 3: set()})


def test_score_denominator_and_integration():
    # Two misses beyond 1 K, at least one beyond 3 K. SSE >= 1 + 9.
    out = a.score_bounds([(Q(1), Q(3)), (Q(6), Q(6))], [(1, 2), (3, 1)])
    assert out["mae_floor_microkelvin"] == 2_000_000
    assert out["sse_floor_k2"] == "10"
    assert out["sst_ceiling_k2"] == "13"
    assert out["r2_ceiling_ppm"] == 230770
    assert a.score_bounds([(Q(2), Q(2))], [])["r2_ceiling_ppm"] is None
    with pytest.raises(ValueError):
        a.score_bounds([(Q(1), Q(3))], [(2, 1), (1, 1)])


def test_archive_is_a_comparison_only():
    assert ARCHIVE["posthoc"] and ARCHIVE["material_tc_k"] is None
    assert ARCHIVE["supplement_sha256"] == a.SUPPLEMENT
    assert sum(ARCHIVE["source_categories"].values()) == ARCHIVE["total"] == 250
    assert ARCHIVE["source_categories"]["known-exp-structure"] == 69+4+9
    assert (ARCHIVE["missing"], ARCHIVE["includes_zero"]) == (4, 9)
    for group, counts in dict(as_printed=[45, 27, 14, 3], calorimetry=[44, 28, 14, 3],
                              confirmed=[17, 14, 10, 3], note_review=[8, 7, 4, 2]).items():
        for row, expected in zip(ARCHIVE["intervals"][group], counts, strict=True):
            chains = row["disjoint_chains"]
            pages = [p for chain in chains for p in chain["pages"]]
            assert len(set(pages)) == len(pages)
            assert len(pages)-len(chains) == expected == row["minimum_misses"]
            assert all(c["minimum_ratio_ppm"] >= 10**6 for c in chains)
    assert ARCHIVE["single_deletion_minimum"] == {"0": 7, "1": 6, "2": 3, "5": 1}
    assert a.jarvis_scores() == ARCHIVE["jarvis_single_pair"]
    assert ARCHIVE["jarvis_single_pair"]["either"]["r2_ceiling_ppm"] == 954439
    assert ARCHIVE["score_bounds"]["as_printed"]["fixed"]["r2_ceiling_ppm"] == 814057
    assert ARCHIVE["score_bounds"]["as_printed"]["single_deletion_max_r2_ppm"] == 841913
    links = ARCHIVE["lookup_only"]
    assert Counter(r["status"] for r in links) == dict(
        different_dimension=2, symmetry_sensitive=1, possible_link=3, no_link=9)
    assert {r["formula"] for r in links if r["candidates"]} == {"MoN", "NbRu3C", "TaS"}


@pytest.mark.skipif("SC_AUDIT_SUPPLEMENT" not in os.environ, reason="Requires the source PDF")
def test_brute_force_all_reviewed_subsets():
    records = a.dataset(Path(os.environ["SC_AUDIT_SUPPLEMENT"]))
    rows = [r for r in records if r.confirmed and r.target and r.target[0] > 0
            and r.page not in a.FLAGS]
    assert [r.page for r in rows] == [24, 32, 37, 41, 42, 44, 45, 48, 52, 67, 71, 76]
    assert a.worst_pair(rows) == dict(pages=[44, 48], expansion_k=10, ratio_floor_ppm=1013708)
    assert a.scores(rows) == ARCHIVE["score_bounds"]["note_review"]
    subset = [r for r in rows if r.formula != "MgB2"]
    assert a.envelope(subset, a.windows(subset, Q(0)))["r2_ceiling_ppm"] == 730749
    # JP07. Directly cross-multiply the first and asymptotic inequalities.
    # Do not call the production ratio, graph construction or matching.
    for eta, kind in [(Q(0), "fixed"), (Q("0.1"), "ten_percent")]:
        edges = {}
        for i, x in enumerate(rows):
            for j, y in enumerate(rows):
                left = (1-eta)*x.weight
                right = (1+eta)*y.weight
                h = (2*a.PI_HI*a.KB_EXACT/x.energy_mev)**2
                k = (2*a.PI_LO*a.KB_EXACT/y.energy_mev)**2
                for m in range(1+int(50*(y.target[0]-x.target[1]))):
                    t, u = x.target[1]+Q(m, 100), y.target[0]-Q(m, 100)
                    if (t >= u or left*(1+k*u*u) <= right*(1+h*t*t)
                            or left*(x.energy_mev*u)**2 <= right*(y.energy_mev*t)**2):
                        break
                    edges[i, j] = m
        # Each subset is free of edges once its last conflict expires.
        ends = {}
        for mask in range(1 << len(rows)):
            end = max((d for (i, j), d in edges.items() if mask >> i & 1 and mask >> j & 1),
                      default=-1)
            ends[end] = max(ends.get(end, 0), mask.bit_count())
        counts = [len(rows)-max(n for d, n in ends.items() if d < m)
                  for m in range(max(edges.values())+1)]
        if eta == 0:
            assert [counts[m] for m in (0, 100, 200, 500)] == [8, 7, 4, 2]
        stats = ARCHIVE["score_bounds"]["note_review"][kind]
        assert Q(stats["sse_floor_k2"]) == sum(Q((2*m-1)*n, 10000)
                                               for m, n in enumerate(counts) if m)
        assert stats["mae_floor_microkelvin"] == sum(counts[1:])*10000//len(rows)
