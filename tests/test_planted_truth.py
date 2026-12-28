"""Each demo plants a known truth in its synthetic data. After `make all`, these tests check
that its analysis recovers that truth. The planted values are set in each generate_data.py."""
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]


def table(name):
    path = ROOT / name
    assert path.exists(), f"{name} is missing: run `make all` first"
    return pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",")


def test_methylation_rates_match_the_planted_ones():
    qc = table("methylation-sequencing/data/qc_summary.tsv")
    assert len(qc) == 2
    assert qc["mCpG"].tolist() == pytest.approx([0.78, 0.78], abs=0.01)
    assert qc["conversion_efficiency"].tolist() == pytest.approx([0.997, 0.997], abs=0.001)
    assert qc["methylated_control_protection"].tolist() == pytest.approx([0.972, 0.972], abs=0.005)


def test_umi_collapse_recovers_the_molecules_and_naive_counting_does_not():
    counts = table("scrnaseq-umi-dedup/data/counts.tsv")
    planted = 3000
    assert counts["directional_umi"].sum() == pytest.approx(planted, rel=0.01)
    assert counts["adjacency_umi"].sum() == pytest.approx(planted, rel=0.01)
    assert counts["naive_umi"].sum() > 1.1 * planted


def test_cell_calling_admits_no_empty_barcode():
    cells = table("scrnaseq-cell-calling/data/cell_qc.tsv")
    real = cells["truth"] == "cell"
    assert real.sum() == 1200
    assert not cells.loc[~real, "called_cell"].any()
    assert cells.loc[real, "called_cell"].mean() > 0.8


def test_differential_expression_is_precise_and_never_flips_a_sign():
    truth = table("rna-seq/data/truth_de.tsv").set_index("gene")["log2fc_true"]
    called = table("rna-seq/data/de_results.tsv").query("called").set_index("gene")["log2fc"]
    hits = called[called.index.isin(truth.index)]
    assert len(truth) == 120
    assert len(hits) / len(called) > 0.8
    assert len(hits) / len(truth) > 0.5
    assert (hits * truth[hits.index] > 0).all()


def test_index_hopping_rate_matches_the_injected_one():
    pairs = table("demux-index-hopping/data/hopping_matrix.csv").set_index("i7_sample").to_numpy()
    hopped = pairs.sum() - pairs.trace()
    assert hopped / pairs.sum() == pytest.approx(0.02, abs=0.002)


def test_every_planted_copy_number_change_is_called_and_nothing_else():
    key = ["chrom", "start_bin", "end_bin", "type"]
    truth = table("cnv-ploidy/data/truth.tsv")[key]
    called = table("cnv-ploidy/data/called_segments.tsv")[key]
    assert called.values.tolist() == truth.values.tolist()


def test_every_variant_above_5_percent_is_found():
    truth = table("variant-calling/data/truth_vs_calls.tsv")
    assert len(truth) == 30
    assert truth.loc[truth["true_af"] >= 0.05, "called"].all()


def test_the_executed_transfers_match_the_worklist():
    plan = table("pcr-enrichment-automation/data/worklist.csv")
    ran = table("pcr-enrichment-automation/data/protocol_summary.tsv")
    assert ran["transfers"].sum() == len(plan) == 11
    assert ran["volume_ul"].sum() == plan["volume_ul"].sum()
