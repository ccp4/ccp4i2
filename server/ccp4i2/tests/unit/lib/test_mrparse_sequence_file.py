"""The mrparse wrapper hands MrParse FASTA, whatever the sequence file was:
MrParse refused a PIR file without a '*' terminator (gpt-oss, round
r1-baseline, vapd_mr)."""
from ccp4i2.wrappers.mrparse.script.mrparse_wrapper import _is_pir, fasta_lines_from_pir


def test_pir_is_recognised_and_fasta_is_not():
    assert _is_pir([">P1;vapd", "title", "ACDE*"])
    assert _is_pir([">DL;dna", "title", "ACGT"])
    assert not _is_pir([">vapd", "ACDE"])
    assert not _is_pir(["ACDE"])


def test_pir_records_become_fasta_without_title_or_terminator():
    pir = [">P1;vapd", "VapD protein", "MHHHHHH", "ACDEFG*", ">P1;second", "another title", "KLMN*"]
    assert fasta_lines_from_pir(pir) == [">vapd", "MHHHHHH", "ACDEFG", ">second", "KLMN"]
