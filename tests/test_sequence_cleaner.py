
from bioinformatics.sequence_cleaner import clean_sequence


def test_uppercase_conversion():
    assert clean_sequence("atgc") == "ATGC"


def test_invalid_character_removal():
    assert clean_sequence("ATGCXYZ123") == "ATGC"


def test_valid_dna_sequence():
    assert clean_sequence("ATGCGTAC") == "ATGCGTAC"

w
def test_empty_sequence():
    assert clean_sequence("") == ""


def test_rna_sequence():
    assert clean_sequence("augcu", "RNA") == "AUGCU"
