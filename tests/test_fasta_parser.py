
from bioinformatics.fasta_parser import parse_fasta


def test_single_sequence(tmp_path):
    file = tmp_path / "sample.fasta"
    file.write_text(">Sequence_1\nATGC\n")

    result = parse_fasta(file)

    assert result == {"Sequence_1": "ATGC"}


def test_multiple_sequences(tmp_path):
    file = tmp_path / "sample.fasta"
    file.write_text(
        ">Sequence_1\nATGC\n"
        ">Sequence_2\nGGCC\n"
    )

    result = parse_fasta(file)

    assert len(result) == 2
    assert result["Sequence_1"] == "ATGC"
    assert result["Sequence_2"] == "GGCC"


def test_empty_file(tmp_path):
    file = tmp_path / "empty.fasta"
    file.write_text("")

    assert parse_fasta(file) == {}


def test_multiline_sequence(tmp_path):
    file = tmp_path / "sample.fasta"
    file.write_text(">Sequence_1\nATGC\nGTAC\n")

    result = parse_fasta(file)

    assert result["Sequence_1"] == "ATGCGTAC"
