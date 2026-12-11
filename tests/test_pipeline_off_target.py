
import pytest

from bioinformatics.pipeline import analyze_fasta


@pytest.fixture
def fasta_file(tmp_path):
    file_path = tmp_path / "sequences.fasta"

    file_path.write_text(
        ">target_sequence\n"
        "ACGTACGTAGG\n"
        ">second_sequence\n"
        "TTTTTTTTTTT\n",
        encoding="utf-8",
    )

    return file_path


def test_pipeline_returns_empty_off_targets_without_guide(fasta_file):
    result = analyze_fasta(fasta_file)

    assert result["off_target_results"] == []


def test_pipeline_finds_off_target_matches_for_guide(fasta_file):
    result = analyze_fasta(
        fasta_file,
        guide_sequence="ACGTACGT",
        max_mismatches=0,
    )

    matches = result["off_target_results"]

    assert len(matches) == 1
    assert matches[0]["sequence_id"] == "target_sequence"
    assert matches[0]["start"] == 0
    assert matches[0]["end"] == 8
    assert matches[0]["strand"] == "+"
    assert matches[0]["mismatch_count"] == 0
    assert matches[0]["pam_sequence"] == "AGG"


def test_pipeline_scans_all_fasta_records(fasta_file):
    result = analyze_fasta(
        fasta_file,
        guide_sequence="ACGTACGT",
        max_mismatches=0,
    )

    sequence_ids = {
        match["sequence_id"]
        for match in result["off_target_results"]
    }

    assert "target_sequence" in sequence_ids
    assert "second_sequence" not in sequence_ids


def test_pipeline_rejects_invalid_guide_sequence(fasta_file):
    with pytest.raises(ValueError):
        analyze_fasta(
            fasta_file,
            guide_sequence="ACGTXYZ",
        )
