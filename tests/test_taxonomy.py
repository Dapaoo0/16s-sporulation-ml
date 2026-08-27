from pathlib import Path

import pandas as pd
import pytest

from src.taxonomy import extract_genus, load_taxonomy_mapping


FIXTURE = Path(__file__).parent / "fixtures" / "taxonomy_small.tsv"


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        (
            "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;",
            "Bacillus",
        ),
        (
            "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;"
            "Bacillus cereus group;",
            "Bacillus",
        ),
        (
            "Bacteria;Tenericutes;Mollicutes;Acholeplasmatales;"
            "Acholeplasmataceae;Candidatus Phytoplasma;"
            "16SrXII (Stolbur group);",
            "Candidatus Phytoplasma",
        ),
        (
            "Bacteria;Proteobacteria;Alphaproteobacteria;Rhizobiales;"
            "Rhizobiaceae;Rhizobium/Agrobacterium group;",
            None,
        ),
        ("Bacteria;Acidobacteria;environmental samples;", None),
        ("Bacteria;Firmicutes;Clostridia;Clostridiales;", None),
        ("Bacteria;Actinobacteria;Micrococcales;Microbacteriaceae;", None),
        ("Archaea;Euryarchaeota;Methanobacteria;Methanobacterium;", None),
        ("", None),
    ],
)
def test_extract_genus_keeps_only_high_confidence_bacterial_genus(path, expected):
    assert extract_genus(path) == expected


def test_load_taxonomy_mapping_collapses_coordinate_duplicates():
    mapping = load_taxonomy_mapping(
        FIXTURE,
        required_accessions={"AB001777", "ET632854"},
    )

    assert mapping["primaryAccession"].tolist() == ["AB001777", "ET632854"]
    assert mapping["genus"].tolist() == ["Bacillus", "Treponema"]


def test_load_taxonomy_mapping_rejects_conflicting_required_accession(tmp_path):
    path = tmp_path / "mapping.tsv"
    pd.DataFrame(
        {
            "primaryAccession": ["A", "A"],
            "submitted_path": [
                "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus;",
                "Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Geobacillus;",
            ],
            "submitted_name": ["Bacillus a", "Geobacillus b"],
            "ncbi_taxonid": ["1", "2"],
        }
    ).to_csv(path, sep="\t", index=False)

    with pytest.raises(ValueError, match="conflicting taxonomy"):
        load_taxonomy_mapping(path, required_accessions={"A"})
