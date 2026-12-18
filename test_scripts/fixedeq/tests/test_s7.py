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
import realign as ra  # noqa: E402


def test_strip_keeps_only_the_twenty_amino_acids():
    assert ra.strip(b"-AC!D*X?.e-") == b"ACDE"


def test_pair_cost_is_the_sum_of_pairwise_products():
    assert ra.pair_cost([2, 3, 5]) == 2 * 3 + 2 * 5 + 3 * 5
    assert ra.pair_cost([7]) == 0


def test_shards_balance_by_cost_and_are_deterministic():
    costs = {"a": 10, "b": 9, "c": 6, "d": 5, "e": 1}
    where = ra.shards(costs, 2)
    assert where == ra.shards(dict(reversed(list(costs.items()))), 2)
    load = [sum(c for x, c in costs.items() if where[x] == i) for i in (1, 2)]
    assert sorted(load) == [15, 16]


def test_plan_shards_charges_large_loci_their_threads():
    costs = {"a": 100, "b": 10, "c": 10}
    (row,) = ra.plan_shards(costs, 1, (36.0, 1.0), 4, 1, 4, 50, 2.0)
    # a: 3600 s at one thread, 1800 s on 4 cores = 7200 core-s; b and c: 360 core-s each
    assert row["large"] == 1
    assert row["core_hours"] == pytest.approx((7200 + 720) / 3600)
    assert row["spread_hours"] == pytest.approx((7200 + 720) / 4 / 3600)
    assert row["longest_hours"] == pytest.approx(0.5)


def test_checked_alignment_restores_order_and_refuses_changes():
    recs = [("b", b"ACD"), ("e", b""), ("a", b"AD")]
    rows = ra.checked_alignment(recs, b">a\nA-D\n>b\nACD\n")
    assert rows == [("b", b"ACD"), ("e", b"---"), ("a", b"A-D")]
    with pytest.raises(ValueError):
        ra.checked_alignment(recs, b">a\nA-E\n>b\nACD\n")
    with pytest.raises(ValueError):
        ra.checked_alignment(recs, b">a\nAD\n>b\nACD\n")
    with pytest.raises(ValueError):
        ra.checked_alignment(recs, b">a\nA-D\n")


def test_tc_sp():
    a = [("x", b"AC-D"), ("y", b"A-CD"), ("z", b"ACCD")]
    assert ra.tc_sp(a, a) == {"tc": 1.0, "sp": 1.0}
    b = [("x", b"ACD-"), ("y", b"A-CD"), ("z", b"ACCD")]
    # a's columns {x0,y0,z0} {x1,z1} {y1,z2} {x2,y2,z3} hold 3 + 1 + 1 + 3 pairs; b's are {x0,y0,z0} {x1,z1}
    # {x2,y1,z2} {y2,z3}: it keeps 3 + 1 + 1 + 1 of them, and a's first two columns exactly
    assert ra.tc_sp(a, b) == {"tc": 0.5, "sp": 6 / 8}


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
