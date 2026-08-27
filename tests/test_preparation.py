import pandas as pd
from pathlib import Path

from src.preparation import deduplicate_sequences, normalize_labels, prepare_dataset


FIXTURES = Path(__file__).parent / "fixtures"


def test_normalize_labels_keeps_only_explicit_binary_tokens():
    frame = pd.DataFrame({"raw_label": ["yes", "no", "unknown"]})

    kept, audit = normalize_labels(frame, {"yes": 1, "no": 0})

    assert kept["label"].tolist() == [1, 0]
    assert audit.loc[audit["raw_label"] == "unknown", "action"].item() == "drop"


def test_deduplicate_collapses_same_label_and_genus_with_provenance():
    frame = pd.DataFrame(
        {
            "sequence": ["ACGT", "ACGT"],
            "sequence_hash": ["hash-a", "hash-a"],
            "label": [1, 1],
            "genus": ["Bacillus", "Bacillus"],
            "sequence_id": ["s2", "s1"],
        }
    )

    clean, audit = deduplicate_sequences(frame)

    assert len(clean) == 1
    assert clean.iloc[0]["sequence_id"] == "s1"
    assert clean.iloc[0]["original_sequence_ids"] == "s1|s2"
    assert clean.iloc[0]["n_original_records"] == 2
    assert audit.collapsed_records == 1


def test_deduplicate_removes_conflicting_label_group():
    frame = pd.DataFrame(
        {
            "sequence": ["ACGT", "ACGT", "AAAA"],
            "sequence_hash": ["hash-a", "hash-a", "hash-b"],
            "label": [0, 1, 0],
            "genus": ["A", "A", "B"],
            "sequence_id": ["s1", "s2", "s3"],
        }
    )

    clean, audit = deduplicate_sequences(frame)

    assert clean["sequence"].tolist() == ["AAAA"]
    assert audit.conflicting_label_groups == 1
    assert audit.removed_conflicting_records == 2


def test_deduplicate_removes_conflicting_genus_group():
    frame = pd.DataFrame(
        {
            "sequence": ["ACGT", "ACGT", "AAAA"],
            "sequence_hash": ["hash-a", "hash-a", "hash-b"],
            "label": [0, 0, 1],
            "genus": ["A", "B", "C"],
            "sequence_id": ["s1", "s2", "s3"],
        }
    )

    clean, audit = deduplicate_sequences(frame)

    assert clean["sequence"].tolist() == ["AAAA"]
    assert audit.conflicting_genus_groups == 1
    assert audit.removed_conflicting_records == 2


def test_prepare_dataset_returns_reconciled_audit_for_fixture():
    clean, audit = prepare_dataset(
        fasta_path=FIXTURES / "sporulation_small.fasta",
        taxonomy_path=FIXTURES / "taxonomy_small.tsv",
        label_map={"yes": 1, "no": 0},
        min_length=1,
        max_length=100,
        max_ambiguous_fraction=0.5,
    )

    indexed = clean.set_index("sequence_id")
    assert indexed.loc["AB001777.1.1508", "label"] == 0
    assert indexed.loc["AB001777.1.1508", "genus"] == "Bacillus"
    assert indexed.loc["ET632854.1.1312", "label"] == 1
    assert indexed.loc["ET632854.1.1312", "genus"] == "Treponema"
    assert audit["raw_records"] == 2
    assert audit["taxonomy_accession_mapping_rate"] == 1.0
    assert audit["sequence_length_summary"]["minimum"] == 6
    assert audit["sequence_length_summary"]["maximum"] == 8
    assert audit["character_counts"]["N"] == 1
    assert audit["final_records"] == 2
