
import pytest

from backend.main import process_fasta_file


def test_process_fasta_file(tmp_path, monkeypatch):
    fasta_file = tmp_path / "sample.fasta"

    fasta_file.write_text(
        ">seq1\nATGCGTAC\n>seq2\nGGCCATTA\n",
        encoding="utf-8"
    )

    calls = []

    def fake_process_dna_parallel(
        sequence,
        chunk_size=100,
        overlap=0,
        n_workers=2
    ):
        calls.append(sequence)

        return [
            {
                "length": len(sequence),
                "gc_content": 50.0
            }
        ]

    monkeypatch.setattr(
        "backend.main.process_dna_parallel",
        fake_process_dna_parallel
    )

    results = process_fasta_file(
        str(fasta_file),
        chunk_size=4,
        overlap=0,
        n_workers=2
    )

    assert set(results) == {"seq1", "seq2"}
    assert len(calls) == 2
    assert calls[0] == "ATGCGTAC"
    assert calls[1] == "GGCCATTA"


def test_empty_fasta_file_raises_error(tmp_path):
    fasta_file = tmp_path / "empty.fasta"

    fasta_file.write_text("", encoding="utf-8")

    with pytest.raises(ValueError, match="No sequences found"):
        process_fasta_file(str(fasta_file))
