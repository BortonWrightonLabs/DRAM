"""bin/check_hook.py: a Hook's output against the after_combine contract."""

import sys

from click.testing import CliRunner
import polars as pl

from conftest import BIN

sys.path.insert(0, str(BIN))
from check_hook import main  # noqa: E402

BEFORE = "query_id\tinput_fasta\tkofam_id\ng1\tA\tK00001\ng2\tA\tK00002\ng3\tB\t\n"


def run(tmp_path, after=None, extra=None):
    (tmp_path / "IN").mkdir()
    (tmp_path / "OUT").mkdir()
    (tmp_path / "IN/raw-annotations.tsv").write_text(BEFORE)
    if after is not None:
        (tmp_path / "OUT/raw-annotations.tsv").write_text(after)
    if extra is not None:
        (tmp_path / "OUT/extra_annotations.tsv").write_text(extra)
    result = tmp_path / "result.tsv"
    args = [
        "after_combine",
        "my_hook",
        str(tmp_path / "IN"),
        str(tmp_path / "OUT"),
        str(result),
    ]
    outcome = CliRunner().invoke(main, args)
    table = (
        pl.read_csv(result, separator="\t", infer_schema=False)
        if result.exists()
        else None
    )
    return outcome, table


def test_added_column_and_dropped_row_pass(tmp_path):
    outcome, table = run(
        tmp_path,
        after="query_id\tinput_fasta\tkofam_id\tflag\ng1\tA\tK00001\tV\ng3\tB\t\tM\n",
    )
    assert outcome.exit_code == 0
    assert table["query_id"].to_list() == ["g1", "g3"]
    assert table["flag"].to_list() == ["V", "M"]


def test_dropped_key_column_fails_naming_the_hook(tmp_path):
    outcome, table = run(tmp_path, after="input_fasta\tkofam_id\nA\tK00001\n")
    assert outcome.exit_code != 0
    assert "Hook my_hook" in str(outcome.exception) and "query_id" in str(
        outcome.exception
    )
    assert table is None


def test_unknown_gene_fails(tmp_path):
    outcome, _ = run(tmp_path, after=BEFORE + "g9\tB\tK00009\n")
    assert outcome.exit_code != 0
    assert "g9" in str(outcome.exception)


def test_moved_gene_fails(tmp_path):
    outcome, _ = run(tmp_path, after=BEFORE.replace("g2\tA", "g2\tB"))
    assert outcome.exit_code != 0
    assert "g2" in str(outcome.exception)


def test_no_output_fails(tmp_path):
    outcome, _ = run(tmp_path)
    assert outcome.exit_code != 0
    assert "no raw-annotations.tsv" in str(outcome.exception)


def test_extra_annotations_add_genes_and_columns(tmp_path):
    extra = "query_id\tinput_fasta\tbakta_id\ng1\tA\tb1\ng9\tB\tb9\n"
    outcome, table = run(tmp_path, after=BEFORE, extra=extra)
    assert outcome.exit_code == 0
    rows = {r["query_id"]: r for r in table.iter_rows(named=True)}
    assert set(rows) == {"g1", "g2", "g3", "g9"}
    assert rows["g1"]["bakta_id"] == "b1" and rows["g1"]["kofam_id"] == "K00001"
    assert rows["g9"]["input_fasta"] == "B" and rows["g9"]["kofam_id"] is None


def test_extra_annotations_may_not_repeat_columns_or_move_genes(tmp_path):
    outcome, _ = run(
        tmp_path, after=BEFORE, extra="query_id\tinput_fasta\tkofam_id\ng9\tB\tK1\n"
    )
    assert outcome.exit_code != 0 and "kofam_id" in str(outcome.exception)
    for sub in ("IN", "OUT"):
        for f in (tmp_path / sub).iterdir():
            f.unlink()
        (tmp_path / sub).rmdir()
    outcome, _ = run(
        tmp_path, after=BEFORE, extra="query_id\tinput_fasta\tnote\ng1\tB\tx\n"
    )
    assert outcome.exit_code != 0
