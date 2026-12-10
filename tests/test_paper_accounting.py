"""Check that the preprint quotes statistics from the table it describes."""
from pathlib import Path

import pytest

from wvdm_sc.benchmarks import compute_validation_metrics


def test_printed_temperature_table_and_summary():
    paper = (Path(__file__).parents[1] / "paper/wvdm_superconductivity_paper.tex").read_text()
    table = paper.split(r"\label{tab:validation}", 1)[1].split(r"\bottomrule", 1)[0]
    pairs = []
    hold = []
    for line in table.splitlines():
        cells = line.split(" & ")
        if len(cells) != 8 or cells[0].strip() == "Compound":
            continue
        pair = float(cells[4]), float(cells[5].split()[0])
        count = 2 if " / " in cells[0] else 1
        pairs.extend([pair] * count)
        if "Holdout" in cells[1]:
            hold.extend([pair] * count)
    assert (len(pairs), len(hold)) == (21, 8)
    all_scores = compute_validation_metrics(*zip(*pairs))
    hold_scores = compute_validation_metrics(*zip(*hold))
    assert all_scores["mae_k"] == pytest.approx(5.08)
    assert all_scores["sc_only_mae_k"] == pytest.approx(7.11)
    for scores in (all_scores, hold_scores):
        assert f'R^2 = {scores["r2_score"]:.3f}' in paper
        assert rf'\rho = {scores["spearman_rho"]:.3f}' in paper
