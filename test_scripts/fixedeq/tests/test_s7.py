"""S7's data driver, test_scripts/fixedeq/s7/orthomam.py (decision 048), on constructed inputs only."""
import sys
import tarfile
from pathlib import Path

import pytest

FIXEDEQ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FIXEDEQ))
sys.path.insert(0, str(FIXEDEQ / "s7"))
from oracle import readers  # noqa: E402
import orthomam as om  # noqa: E402


def test_blob_sha1_is_gits():
    """git hash-object --no-filters of b'hello\\n', run in this repository's shell on 2026-12-17."""
    assert om.blob_sha1(b"hello\n") == "ce013625030ba8dba906f756967f9e9ca394464a"


def test_parse_fasta_joins_lines_and_refuses_bad_input():
    recs = om.parse_fasta(b">a\nAC-\nDE\r\n\n>b\nA--DE\n")
    assert recs == [("a", b"AC-DE"), ("b", b"A--DE")]
    with pytest.raises(ValueError):
        om.parse_fasta(b"ACD\n>a\nACD\n")
    with pytest.raises(ValueError):
        om.parse_fasta(b">\nACD\n")


def test_locus_summary_counts_structure_not_composition():
    recs = [("a", b"ACD-E"), ("b", b"AC-DE"), ("c", b"-----"), ("d", b"XX?!-"), ("e", b"A-CDE")]
    s = om.locus_summary(recs)
    assert s["aligned"] and s["columns"] == 5 and s["names_unique"]
    assert s["with_residue"] == ["a", "b", "e"] and s["no_residue"] == 2
    assert s["identical_extra"] == 2                   # a, b and e are all ACDE once ungapped
    assert dict(s["other_chars"]) == {"X": 2, "?": 1, "!": 1}
    assert s["protein_letters"] and s["mean_ungapped"] == 4.0
    t = om.locus_summary([("a", b"AC*D*--"), ("b", b"A*CD---"), ("c", b"ACDE*--")])
    assert (t["stars_terminal"], t["stars_internal"]) == (2, 2)
    assert not om.locus_summary([("a", b"ACGT"), ("b", b"ACG")])["aligned"]
    assert not om.locus_summary([("a", b"ACGTN-"), ("b", b"ACGTRY")])["protein_letters"]
    assert not om.locus_summary([("a", b"AC"), ("a", b"AC")])["names_unique"]


def test_group_tips_partition_and_overlap():
    groups = {"g1": ("A", "B"), "g2": ("C", "D"), "g3": ("E", "F")}
    tree = readers.parse_newick("((A,B),((C,D),(E,F)));")
    tips = frozenset("ABCDEF")
    found = om.group_tips(tree, groups)
    assert found == {"g1": frozenset("AB"), "g2": frozenset("CD"), "g3": frozenset("EF")}
    assert om.partition_problems(found, tips) == []
    # an anchor placed outside its expected clade swallows another group
    moved = om.group_tips(readers.parse_newick("((A,(B,(C,D))),(E,F));"), groups)
    assert "g1 and g2 overlap" in om.partition_problems(moved, tips)
    assert om.partition_problems({"g1": frozenset("AB")}, tips) == ["4 tips in no group"]
    with pytest.raises(ValueError):
        om.group_tips(tree, {"g": ("A", "Z")})


def test_unsafe_members():
    ok, up, link = tarfile.TarInfo("./x/train/train_1.aln"), tarfile.TarInfo("../x"), tarfile.TarInfo("./l")
    link.type = tarfile.SYMTYPE
    assert om.unsafe(ok) is None
    assert om.unsafe(up) == "path leaves the archive"
    assert om.unsafe(link) == "neither a regular file nor a directory"
    assert om.unsafe(tarfile.TarInfo("/abs")) == "path leaves the archive"
