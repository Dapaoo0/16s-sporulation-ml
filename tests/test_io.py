from pathlib import Path

import pytest

from src.io import parse_trait_description, read_trait_fasta


FIXTURE = Path(__file__).parent / "fixtures" / "sporulation_small.fasta"


def test_read_trait_fasta_extracts_observed_header_shape():
    """Changing header parsing must not detach labels from sequences."""
    frame = read_trait_fasta(FIXTURE)

    assert frame.columns.tolist() == [
        "sequence_id",
        "description",
        "sequence",
        "raw_label",
    ]
    assert frame["sequence_id"].tolist() == [
        "AB001777.1.1508",
        "ET632854.1.1312",
    ]
    assert frame["raw_label"].tolist() == ["no", "yes"]
    assert frame.loc[0, "sequence"] == "acgtn-"


def test_parse_trait_description_rejects_wrong_trait_name():
    with pytest.raises(ValueError, match="sporulation"):
        parse_trait_description("AB001777.1.1508;motility=yes")


def test_parse_trait_description_rejects_missing_label():
    with pytest.raises(ValueError, match="header"):
        parse_trait_description("AB001777.1.1508")

