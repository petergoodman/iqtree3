"""CR's equivalence comparison (nqc/equivalence.py; CODE_PLAN.md section 3.9) on synthetic suites, and
the entry-points case's helpers: each rule of the comparison, the placeholder, the per-partition
ModelFinder mask, the determinism control, threaded runs, the message commit's expected differences,
and the control build's instruction comparison."""
import gzip
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "nqc"))
import equivalence as eq  # noqa: E402
import nqcchecks as nc  # noqa: E402

GATE, CAND, FROZEN = "/bins/gate/iqtree3", "/bins/cand/iqtree3", "/bins/frozen/iqtree3"
SHA = {GATE: "a" * 64, CAND: "b" * 64, FROZEN: "c" * 64}
REPORT = ("IQ-TREE 3.1.4 built Oct 25 2026\n\nInput file name: {root}/data/x.phy\n\n"
          "REFERENCES\n----------\n\ncite\n\n"
          "SUBSTITUTION PROCESS\n--------------------\n\nModel: NQC read from {root}/data\n\n"
          "TIME STAMP\n----------\n\nDate and time: now\n")
CHECKPOINT = "--- # 1\nModelNonrevFixedEq:\n coordinates: 1,2\n target: 0.5,0.5\n"
HELP = ("IQ-TREE version 3.1.4 for Linux x86 64-bit built Oct 25 2026\nUsage: iqtree [-s ALIGNMENT]\n"
        + eq.H1_OLD + "\n  --nqc-domain LO,HI\n")
M1_OLD, M1_NEW = next(iter(eq.MESSAGES.items()))


def files(root):
    return {
        "stdout.txt": f"IQ-TREE banner\nReading {root}/data/x.phy\nNQC seed\n1. Initial log-likelihood: -100.25 "
                      "(took 0.0053710938 wall-clock sec)\nother line\nOptimal log-likelihood: -99.5\n",
        "probe.iqtree": REPORT.format(root=root),
        "probe.treefile": "((A:1,B:1):0.5,C:1);\n",
        "probe.ckp.gz": CHECKPOINT,
        "probe.1.ckp.gz": CHECKPOINT,
        "probe.NQC.qmat": b"-1 1\n1 -1\n0.5 0.5\n",
        "probe.NQC.info": f"# NQC export record of probe.NQC.qmat (decisions 009 and 010)\nmodel: NQC\n"
                          f"command: iqtree3 -s {root}/data/x.phy\nexport_lnl: -99.5\n",
    }


def suite(root, binary=GATE, edit=None, runs=("a", "b"), threaded=(), frozen=(), codes=None, args=None,
          failed_checks=0, **prov):
    """An nqcchecks.py output: results.json and one directory per run; edit(name, files) changes a
    run's files before they are written."""
    root.mkdir()
    records = []
    for name in (*runs, *threaded, *frozen):
        content = files(root)
        if edit:
            edit(name, content)
        (root / name).mkdir()
        for fname, value in content.items():
            path = root / name / fname
            if fname.endswith(".gz"):
                with gzip.open(path, "wt", encoding="utf-8") as fh:
                    fh.write(value)
            elif isinstance(value, bytes):
                path.write_bytes(value)
            else:
                path.write_text(value, encoding="utf-8")
        records.append({"name": name, "args": (args or {}).get(name, ["-s", f"{root}/data/x.phy", "-m", "NQC"]),
                        "threads": 4 if name in threaded else 1, "exit_code": (codes or {}).get(name, 0),
                        "wall_s": 1.0, "binary": FROZEN if name in frozen else binary})
    provenance = {"out": str(root), "binary": {"path": binary, "sha256": SHA[binary]},
                  "alisim": {"path": FROZEN, "sha256": SHA[FROZEN]}, "git_commit": "c0ffee", "git_clean": True,
                  "twopart": {"sha256": {"twopart.phy": "1"}}, **prov}
    results = {"case": [{"check": "x", "passed": True}] + [{"check": "y", "passed": False}] * failed_checks}
    (root / "results.json").write_text(json.dumps({"provenance": provenance, "runs": records, "results": results}),
                                       encoding="utf-8")
    return root


def run_compare(r, c, message=False, h1=None, changed=(), help_texts=((0, HELP), (0, HELP))):
    rows, record = eq.compare(r, c, message, h1, list(changed) if changed is not None else None, help_texts)
    return [row["check"] for row in rows if row["passed"] is False], rows, record


def only_in(name, change):
    def edit(run, content):
        if run == name:
            change(content)
    return edit


def test_identical_suites_with_different_roots_pass(tmp_path):
    failed, rows, record = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND))
    assert failed == []
    assert {n: x["class"] for n, x in record.items()} == {"a": "compared", "b": "compared"}
    assert record["a"]["stdout_lines"] == [3, 3]


def test_without_the_placeholder_the_roots_would_differ(tmp_path):
    failed, _, _ = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, out="/elsewhere"))
    assert "premise: the same arguments and thread counts in every run" in failed
    assert "compared runs identical (decision 021)" in failed


def sub(fname, old, new):
    def change(content):
        content[fname] = content[fname].replace(old, new)
    return change


@pytest.mark.parametrize("change", [
    sub("probe.iqtree", "Model: NQC", "Model: NQC2"),
    sub("probe.iqtree", "cite", "cite2"),            # REFERENCES included
    sub("probe.treefile", "0.5", "0.6"),
    sub("probe.ckp.gz", "1,2", "1,3"),
    sub("probe.1.ckp.gz", "1,2", "1,3"),
    sub("probe.NQC.qmat", b"0.5 0.5", b"0.5 0.50"),
    sub("probe.NQC.info", "export_lnl: -99.5", "export_lnl: -99.6"),
    sub("probe.NQC.info", "(decisions 009 and 010)", "(decision 009)"),
    sub("stdout.txt", "-100.25", "-100.26"),
    sub("stdout.txt", "NQC seed\n", ""),
    lambda content: content.pop("probe.1.ckp.gz"),
], ids=["section", "references", "treefile", "final-checkpoint", "numbered-checkpoint", "qmat", "info-field",
        "info-first-line", "stdout-line", "stdout-missing-line", "numbered-checkpoint-missing"])
def test_each_compared_item_that_differs_fails(tmp_path, change):
    failed, _, record = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, only_in("a", change)))
    assert failed == ["compared runs identical (decision 021)"]
    assert record["a"]["differences"] and not record["b"]["differences"]


def test_a_differing_exit_code_fails(tmp_path):
    failed, _, record = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, codes={"a": 2}))
    assert failed == ["compared runs identical (decision 021)"]
    assert any(d.startswith("report (exit code)") for d in record["a"]["differences"])


@pytest.mark.parametrize("change", [
    sub("probe.iqtree", "now", "later"),             # TIME STAMP
    sub("probe.iqtree", "Oct 25", "Dec  1"),         # the header
    sub("probe.NQC.info", "command: iqtree3", "command: /other/iqtree3"),
    sub("stdout.txt", "other line", "another line"),
    sub("stdout.txt", "0.0053710938", "0.0110158920"),
], ids=["time-stamp", "header", "command", "uncompared-stdout", "start-line-time"])
def test_skipped_items_are_not_compared(tmp_path, change):
    failed, _, _ = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, only_in("a", change)))
    assert failed == []


COLUMNS = "Model                  LogL         AIC      w-AIC        AICc     w-AICc         BIC      w-BIC\n"
PER_PARTITION = (
    "ModelFinder\n-----------\n\nBest-fit model according to BIC: LG+G4:a.phy,LG+G4:b.phy\n\n"
    "List of best-fit models per partition:\n\n  ID  " + COLUMNS +
    "   1  LG+G4            -11005.824   22055.648 + 4.69e-310   22057.401 +     -nan   22152.380 +        0\n"
    "   2  LG+G4            -10098.698   20241.395 + 4.69e-310   20243.149 +     -nan   20338.128 +        0\n\n"
    "AIC, w-AIC   : Akaike information criterion scores and weights.\n\n")
SORTED = (
    "ModelFinder\n-----------\n\nBest-fit model according to BIC: LG+G4\n\n"
    "List of models sorted by BIC scores: \n\n" + COLUMNS +
    "LG+G4            -11005.824   22055.648 +    0.731   22057.401 +    0.729   22152.380 +    0.998\n"
    "LG+I+G4          -11005.100   22056.200 -    0.269   22058.100 -    0.271   22163.000 -  0.00197\n\n")


def with_table(table, old=None, new=None):
    """An edit that puts a ModelFinder section into every run's report, changed in run a."""
    def edit(name, content):
        text = table.replace(old, new) if name == "a" and old else table
        content["probe.iqtree"] = content["probe.iqtree"].replace("SUBSTITUTION PROCESS\n",
                                                                  text + "SUBSTITUTION PROCESS\n")
    return edit


@pytest.mark.parametrize("old, new", [("+ 4.69e-310", "- 4.64e-310"), ("+     -nan", "+      0.5"),
                                      ("+        0\n", "-        1\n")], ids=["w-AIC", "w-AICc", "w-BIC"])
def test_per_partition_weights_and_flags_are_masked(tmp_path, old, new):
    failed, rows, record = run_compare(suite(tmp_path / "R", edit=with_table(PER_PARTITION)),
                                       suite(tmp_path / "C", CAND, with_table(PER_PARTITION, old, new)))
    assert failed == []
    assert record["a"]["masked_rows"] == [2, 2]
    row = next(r for r in rows if r["check"].startswith("per-partition ModelFinder"))
    assert row["runs"] == {"a": [2, 2], "b": [2, 2]}


@pytest.mark.parametrize("table, old, new", [
    (PER_PARTITION, "22055.648", "22055.649"),
    (PER_PARTITION, "-11005.824", "-11005.825"),
    (PER_PARTITION, "1  LG+G4  ", "1  JTT+G4 "),
    (SORTED, "0.731", "0.732"),
    (SORTED, "+    0.731", "-    0.731"),
], ids=["score", "log-likelihood", "model", "sorted-weight", "sorted-flag"])
def test_the_rest_of_modelfinder_still_counts(tmp_path, table, old, new):
    failed, _, record = run_compare(suite(tmp_path / "R", edit=with_table(table)),
                                    suite(tmp_path / "C", CAND, with_table(table, old, new)))
    assert failed == ["compared runs identical (decision 021)"]
    assert record["a"]["differences"] and not record["b"]["differences"]


def test_a_row_of_another_form_ends_the_table_unmasked():
    masked, count = eq.masked_weights(PER_PARTITION.replace("20241.395 + ", "20241.395   "))
    assert count == 1
    assert masked.count("<weight>") == 3 and "20241.395   4.69e-310" in masked


OBJDUMP = ("\nprobe:     file format elf64-x86-64\n\nDisassembly of section .text:\n\n"
           "0000000000401000 <_start>:\n"
           "  401000:\tmov    0x1d5c(%rip),%rax        # 402d63 <x>\n"
           "  401007:\tcall   4a5b60 <_ZN3fooEv>\n"
           "  40100c:\tadd    $0x10,%rsp\n")


def test_the_control_masks_what_moves_with_the_data():
    moved = OBJDUMP.replace("0x1d5c", "0x1d3c").replace("402d63", "402d43").replace("4a5b60", "4a5b70")
    assert eq.normalized(OBJDUMP) == eq.normalized(moved) == ["mov    RIP,%rax", "call   ADDR", "add    $0x10,%rsp"]
    assert eq.instruction_row(eq.normalized(OBJDUMP), eq.normalized(moved))["passed"] is True


@pytest.mark.parametrize("change", [lambda t: t.replace("add ", "sub "), lambda t: t.replace("$0x10", "$0x18"),
                                    lambda t: t.replace("%rax", "%rbx"), lambda t: t.rsplit("  40100c", 1)[0]],
                         ids=["mnemonic", "immediate", "register", "missing"])
def test_the_control_sees_a_changed_instruction(change):
    assert eq.instruction_row(eq.normalized(OBJDUMP), eq.normalized(change(OBJDUMP)))["passed"] is False


@pytest.mark.parametrize("runs", [("a",), ("a", "b", "x")], ids=["missing", "extra"])
def test_a_missing_or_extra_run_fails_the_premise(tmp_path, runs):
    failed, _, _ = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, runs=runs))
    assert "premise: the same run names" in failed


def test_different_arguments_or_threads_fail_the_premise(tmp_path):
    r = suite(tmp_path / "R")
    failed, _, _ = run_compare(r, suite(tmp_path / "C", CAND, args={"a": ["-s", "y.phy"]}))
    assert "premise: the same arguments and thread counts in every run" in failed
    failed, _, _ = run_compare(r, suite(tmp_path / "C2", CAND, runs=("a",), threaded=("b",)))
    assert "premise: the same arguments and thread counts in every run" in failed


def test_a_binary_missing_from_the_provenance_fails_the_premise(tmp_path):
    failed, _, _ = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, alisim=None, frozen=("f",)))
    assert "premise: every run's binary named in its suite's provenance" in failed


def test_other_data_fails_the_premise(tmp_path):
    r = suite(tmp_path / "R")
    failed, _, _ = run_compare(r, suite(tmp_path / "C", CAND, twopart={"sha256": {"twopart.phy": "2"}}))
    assert "premise: the same twopart and toy data (SHA-256)" in failed
    failed, _, _ = run_compare(r, suite(tmp_path / "C2", CAND, toy={"toy.phy": "1"}))
    assert "premise: the same twopart and toy data (SHA-256)" in failed


@pytest.mark.parametrize("changed, passes", [([], True), (["test_scripts/fixedeq/nqc/nqcchecks.py"], False),
                                             (None, False)], ids=["outside", "inside", "unknown"])
def test_commits_may_differ_only_outside_the_check_scripts(tmp_path, changed, passes):
    failed, _, _ = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, git_commit="d00d"), changed=changed)
    assert ("premise: one commit, or commits differing outside test_scripts/fixedeq/" not in failed) == passes


def test_an_unclean_suite_or_a_failed_check_fails(tmp_path):
    failed, _, _ = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND, git_clean=False, failed_checks=1))
    assert set(failed) == {"premise: both suites from a clean tree", "suite: every asserted check of C passed"}


def test_a_difference_in_a_run_by_a_common_binary_is_non_determinism(tmp_path):
    r = suite(tmp_path / "R", frozen=("f",))
    c = suite(tmp_path / "C", CAND, only_in("f", sub("stdout.txt", "-99.5", "-99.4")), frozen=("f",))
    failed, _, record = run_compare(r, c)
    assert record["f"]["class"] == "control"
    assert failed == ["determinism control: runs by a binary common to both sides identical (stop for Peter)"]


def test_when_both_sides_used_one_binary_every_run_is_a_control(tmp_path):
    failed, _, record = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C"))
    assert failed == [] and {x["class"] for x in record.values()} == {"control"}


def test_threaded_runs_are_reported_not_compared(tmp_path):
    r = suite(tmp_path / "R", threaded=("t",))
    c = suite(tmp_path / "C", CAND, only_in("t", sub("probe.NQC.info", "-99.5", "-99.6")), threaded=("t",))
    failed, rows, record = run_compare(r, c)
    assert failed == [] and "t" not in record
    row = next(x for x in rows if x["check"].startswith("threaded runs"))
    assert row["count"] == 1 and row["largest_relative_export_lnl"] == pytest.approx(0.1 / 99.5)


def message_suites(tmp_path, r_change=None, c_change=None):
    """R with M1's old line in run a; C with the message commit's .info first line in every run."""
    def c_edit(name, content):
        sub("probe.NQC.info", " (decisions 009 and 010)", "")(content)
        if name == "a" and c_change:
            c_change(content)
    r = suite(tmp_path / "R", edit=only_in("a", r_change) if r_change else None)
    return r, suite(tmp_path / "C", CAND, c_edit)


def test_m1_to_m4_are_expected_only_with_the_message_commit(tmp_path):
    r, c = message_suites(tmp_path, sub("stdout.txt", "other line", M1_OLD), sub("stdout.txt", "other line", M1_NEW))
    assert run_compare(r, c, True, "dropped")[0] == []
    assert run_compare(r, c)[0] == ["compared runs identical (decision 021)"]


def test_c_keeping_an_old_text_fails_with_the_message_commit(tmp_path):
    r, c = message_suites(tmp_path, sub("stdout.txt", "other line", M1_OLD), sub("stdout.txt", "other line", M1_OLD))
    assert run_compare(r, c, True, "dropped")[0] == ["compared runs identical (decision 021)"]
    r = suite(tmp_path / "R2")
    assert run_compare(r, suite(tmp_path / "C2", CAND), True, "dropped")[0] == ["compared runs identical (decision 021)"]


def test_w1_pairs_are_removed_from_c_and_counted(tmp_path):
    pair = "\n".join(eq.W1) + "\n"
    r, c = message_suites(tmp_path, c_change=sub("stdout.txt", "NQC seed\n", pair + "NQC seed\n" + pair))
    failed, rows, record = run_compare(r, c, True, "dropped")
    assert failed == [] and record["a"]["w1_pairs"] == 2
    assert run_compare(r, c)[0] == ["compared runs identical (decision 021)"]


def test_a_w1_pair_after_a_print_without_a_newline_is_removed(tmp_path):
    """At -v IQ-TREE's tree print ends without a newline, and W1's first line follows it."""
    pair = "\n".join(eq.W1) + "\n"
    r, c = message_suites(tmp_path, sub("stdout.txt", "NQC seed\n", "(A,B);NQC seed\n"),
                          sub("stdout.txt", "NQC seed\n", "(A,B);" + pair + "NQC seed\n"))
    failed, _, record = run_compare(r, c, True, "dropped")
    assert failed == [] and record["a"]["w1_pairs"] == 1


def test_the_message_commit_leaves_runs_by_a_common_binary_unchanged(tmp_path):
    def c_edit(name, content):
        if name != "f":
            sub("probe.NQC.info", " (decisions 009 and 010)", "")(content)
    r, c = suite(tmp_path / "R", frozen=("f",)), suite(tmp_path / "C", CAND, c_edit, frozen=("f",))
    failed, _, record = run_compare(r, c, True, "dropped")
    assert failed == [] and record["f"]["class"] == "control"


def test_a_lone_w1_line_is_a_difference(tmp_path):
    r, c = message_suites(tmp_path, c_change=sub("stdout.txt", "NQC seed\n", eq.W1[0] + "\nNQC seed\n"))
    assert run_compare(r, c, True, "dropped")[0] == ["compared runs identical (decision 021)"]


def h1_made(text):
    return text.replace(eq.H1_OLD, "\n".join(eq.H1_NEW))


@pytest.mark.parametrize("candidate, h1, passes", [
    (HELP, "dropped", True),
    (h1_made(HELP), "made", True),
    (HELP, "made", False),
    (h1_made(HELP), "dropped", False),
    (HELP.replace("Oct 25 2026", "Dec  1 2026"), "dropped", True),
    (HELP.replace("Usage", "usage"), "dropped", False),
    (h1_made(HELP).replace("LO,HI", "LO HI"), "made", False),
], ids=["dropped", "made", "made-missing", "dropped-but-changed", "date-masked", "other-line", "made-and-other"])
def test_help_differs_by_h1_and_the_build_date_only(candidate, h1, passes):
    assert eq.help_check(HELP, candidate, h1)["passed"] is passes


def test_the_date_mask_covers_only_the_banner():
    text = "IQ-TREE version 3.1.4 built Sep  3 2026\n  file built Oct 25 2026\n"
    assert eq.masked(text) == "IQ-TREE version 3.1.4 built <date>\n  file built Oct 25 2026"


def test_help_exit_codes_must_agree(tmp_path):
    failed, _, _ = run_compare(suite(tmp_path / "R"), suite(tmp_path / "C", CAND), help_texts=((0, HELP), (2, HELP)))
    assert failed == ["-h: identical to R, the build date masked"]


# ---------------------------------------------------------------- the entry-points case's helpers

def test_folder_args_replace_the_concatenated_alignment():
    args = ["-s", Path("/d/twopart.phy"), "-S", Path("/d/twopart.nex"), "--model-joint", "NQC", "-blfix"]
    assert nc.folder_args(args, "-S") == ["-S", "parts", "--model-joint", "NQC", "-blfix"]
    with pytest.raises(ValueError):
        nc.folder_args(["-S", "parts", "--model-joint", "NQC"], "-S")


def test_charset_files_reads_each_charset_file():
    text = ("#nexus\nbegin sets;\n  charset partA.phy = parts/partA.phy: ;\n  charset partB.phy = parts/partB.phy: AA, "
            "1-600;\n  charset other = 1-10;\n  charpartition mymodels =\n    LG+G4{0.5}: partA.phy{1.2};\nend;\n")
    assert nc.charset_files(text) == ["parts/partA.phy", "parts/partB.phy", None]
    assert nc.charpartition(text) == ["LG+G4{0.5}: partA.phy{1.2}"]
