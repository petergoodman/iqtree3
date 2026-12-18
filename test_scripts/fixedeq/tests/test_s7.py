"""S7's drivers in test_scripts/fixedeq/s7/ (decision 048), on constructed inputs only."""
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
import divvierpf as dp  # noqa: E402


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


def test_column_map_accepts_partial_filtering_and_refuses_anything_else():
    inp = [("a", b"ACD-E"), ("b", b"AC-DE"), ("c", b"ACCDE")]
    # column 1 dropped, b's first residue removed
    out = [("a", b"AD-E"), ("b", b"--DE"), ("c", b"ACDE")]
    assert dp.column_map(inp, out) == [0, 2, 3, 4]
    assert dp.column_map(inp, [(n, b"") for n, _ in inp]) == []
    for bad in ([("a", b"AE-E"), ("b", b"--DE"), ("c", b"ACDE")],        # a residue changed
                [("a", b"DA-E"), ("b", b"--DE"), ("c", b"CADE")],        # columns reordered
                [("a", b"ADDE"), ("b", b"--DE"), ("c", b"ACDE")],        # a residue where the input has a gap
                [("b", b"--DE"), ("a", b"AD-E"), ("c", b"ACDE")],        # rows reordered
                [("a", b"AD-E"), ("b", b"--D"), ("c", b"ACDE")],         # unequal widths
                [("a", b"AD-E"), ("b", b"--DE"), ("c", b"-CDE")]):       # a column of one residue
        with pytest.raises(ValueError):
            dp.column_map(inp, bad)


FAKE_DIVVIER = """#!/bin/bash
f="${@: -1}"
[ -e "$f.PP" ] && exit 3
echo pp > "$f.PP"
awk 'NR % 2 == 1 {print; next} {s = substr($0, 1, 1) substr($0, 3); if (NR == 4) s = "-" substr(s, 2); print s}' \\
    "$f" > "${f%.fas}.partial.fas"
"""


def test_filter_one_starts_clean_checks_and_keeps_failures(tmp_path):
    fake = tmp_path / "divvier"
    fake.write_text(FAKE_DIVVIER, newline="\n")
    fake.chmod(0o755)
    run = tmp_path / "run"
    (run / "filtered").mkdir(parents=True)
    (run / "work" / "x").mkdir(parents=True)
    (run / "work" / "x" / "x.fas.PP").write_text("left by a killed job")
    inp = [("a", b"ACD-E"), ("b", b"AC-DE"), ("c", b"ACCDE")]
    rec = dp.filter_one(fake, "x", inp, run)
    assert rec["status"] == "done", rec
    assert (rec["columns_in"], rec["columns_out"], rec["residues_in"], rec["residues_kept"]) == (5, 4, 13, 9)
    assert om.parse_fasta((run / "filtered" / "x.fas").read_bytes()) == [("a", b"AD-E"), ("b", b"--DE"),
                                                                         ("c", b"ACDE")]
    assert not (run / "work" / "x").exists()
    # here the stand-in leaves a column of one residue, so the output is refused and the work directory kept
    rec = dp.filter_one(fake, "y", [("a", b"ACD"), ("b", b"ACD"), ("c", b"-CD")], run)
    assert rec["status"] == "failed" and rec["exit_code"] == 0
    assert not (run / "filtered" / "y.fas").exists() and (run / "work" / "y" / "y.fas.PP").exists()
    with pytest.raises(ValueError):
        dp.filter_one(fake, "z", [("a", b"AC"), ("b", b"--")], run)
