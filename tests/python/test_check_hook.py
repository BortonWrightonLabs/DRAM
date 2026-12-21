"""bin/check_hook.py: a Hook's output against its Hook Point's contract."""

import sys

from click.testing import CliRunner
import polars as pl

from conftest import BIN

sys.path.insert(0, str(BIN))
from check_hook import main  # noqa: E402

BEFORE = "query_id\tinput_fasta\tkofam_id\ng1\tA\tK00001\ng2\tA\tK00002\ng3\tB\t\n"


def run(tmp_path, after=None, extra=None, before=BEFORE):
    (tmp_path / "IN").mkdir(parents=True)
    (tmp_path / "OUT").mkdir()
    (tmp_path / "IN/raw-annotations.tsv").write_text(before)
    if after is not None:
        (tmp_path / "OUT/raw-annotations.tsv").write_text(after)
    if extra is not None:
        (tmp_path / "OUT/extra_annotations.tsv").write_text(extra)
    (tmp_path / "result").mkdir(exist_ok=True)
    result = tmp_path / "result/raw-annotations.tsv"
    args = [
        "after_combine",
        "my_hook",
        *(str(tmp_path / d) for d in ("IN", "OUT", "result")),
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


# Two genomes may share a gene name (tests/gene_key): a gene is its query_id and genome
SHARED = "query_id\tinput_fasta\tkofam_id\nk1_1\tA\tK00001\nk1_1\tB\tK00002\n"


def test_genes_sharing_a_name_pass_unchanged_and_take_extra_columns(tmp_path):
    extra = "query_id\tinput_fasta\tnote\nk1_1\tA\ta\nk1_1\tB\tb\n"
    outcome, table = run(tmp_path, after=SHARED, extra=extra, before=SHARED)
    assert outcome.exit_code == 0, outcome.output
    rows = {r["input_fasta"]: r for r in table.iter_rows(named=True)}
    assert rows["A"]["note"] == "a" and rows["A"]["kofam_id"] == "K00001"
    assert rows["B"]["note"] == "b" and rows["B"]["kofam_id"] == "K00002"


def test_genes_sharing_a_name_may_not_move_or_repeat(tmp_path):
    moved, _ = run(
        tmp_path / "moved", after=SHARED.replace("1\tB", "1\tC"), before=SHARED
    )
    assert moved.exit_code != 0 and "changed the input_fasta" in str(moved.exception)
    repeated, _ = run(
        tmp_path / "repeated", after=SHARED + "k1_1\tA\tK00003\n", before=SHARED
    )
    assert repeated.exit_code != 0 and "repeated genes" in str(repeated.exception)
    extra = "query_id\tinput_fasta\tnote\nk1_1\tA\ta\nk1_1\tA\tb\n"
    twice, _ = run(tmp_path / "twice", after=SHARED, extra=extra, before=SHARED)
    assert twice.exit_code != 0 and "k1_1" in str(twice.exception)


# after_search: one database's formatted hits, one CSV per genome
HITS = {
    "A___formatted_kofam_hits.csv": "query_id,kofam_id,kofam_bitScore\ng1,K1,50\ng2,K2,900\n",
    "B___formatted_kofam_hits.csv": "query_id,kofam_id,kofam_bitScore\ng3,K3,40\n",
}


def run_search(tmp_path, out):
    for d in ("IN", "OUT", "result"):
        (tmp_path / d).mkdir()
    for name, text in HITS.items():
        (tmp_path / "IN" / name).write_text(text)
    for name, text in out.items():
        (tmp_path / "OUT" / name).write_text(text)
    args = [
        "after_search",
        "my_hook",
        *(str(tmp_path / d) for d in ("IN", "OUT", "result")),
    ]
    outcome = CliRunner().invoke(main, args)
    return outcome, {p.name: p.read_text() for p in (tmp_path / "result").iterdir()}


def test_after_search_dropped_hits_and_new_column_pass(tmp_path):
    out = {
        "A___formatted_kofam_hits.csv": "query_id,kofam_id,kofam_bitScore,note\ng2,K2,900,x\n",
        "B___formatted_kofam_hits.csv": "query_id,kofam_id,kofam_bitScore\n",
    }
    outcome, result = run_search(tmp_path, out)
    assert outcome.exit_code == 0
    assert result == out


def test_after_search_new_gene_missing_file_or_query_id_fail(tmp_path):
    outcome, result = run_search(
        tmp_path,
        {
            "A___formatted_kofam_hits.csv": HITS["A___formatted_kofam_hits.csv"]
            + "g9,K9,99\n",
            "extra_annotations.tsv": "query_id\n",
        },
    )
    message = str(outcome.exception)
    assert outcome.exit_code != 0 and "Hook my_hook (after_search)" in message
    assert "g9" in message
    assert "B___formatted_kofam_hits.csv" in message
    assert "extra_annotations.tsv" in message
    assert result == {}
    for d in ("IN", "OUT", "result"):
        for f in (tmp_path / d).iterdir():
            f.unlink()
        (tmp_path / d).rmdir()
    outcome, _ = run_search(
        tmp_path,
        {
            "A___formatted_kofam_hits.csv": "kofam_id\nK1\n",
            "B___formatted_kofam_hits.csv": HITS["B___formatted_kofam_hits.csv"],
        },
    )
    assert outcome.exit_code != 0 and "no query_id column" in str(outcome.exception)


# after_call: one genome's called genes
GENES = {
    "A_called_genes.faa": ">s1_1 # 1 # 9 # 1 # ID=1_1\nMK\n>s1_2 # 20 # 29 # 1 # ID=1_2\nMR\n",
    "A_called_genes.fna": ">s1_1 # 1 # 9 # 1 # ID=1_1\nATG\n>s1_2 # 20 # 29 # 1 # ID=1_2\nATG\n",
    "A_called_genes.gff": "##gff-version  3\ns1\tProdigal\tCDS\t1\t9\t.\t+\t0\tID=s1_1;partial=00\n"
    "s1\tProdigal\tCDS\t20\t29\t.\t+\t0\tID=s1_2;partial=00\n",
}


def drop_s1_2(text):
    """The genome's files without gene s1_2."""
    lines = text.splitlines(keepends=True)
    out, skip = [], False
    for line in lines:
        if line.startswith(">"):
            skip = line.startswith(">s1_2")
        if "ID=s1_2" in line or skip:
            continue
        out.append(line)
    return "".join(out)


def run_call(tmp_path, out):
    for d in ("IN", "OUT", "result"):
        (tmp_path / d).mkdir(exist_ok=True)
    for name, text in GENES.items():
        (tmp_path / "IN" / name).write_text(text)
    for name, text in out.items():
        (tmp_path / "OUT" / name).write_text(text)
    args = [
        "after_call",
        "my_hook",
        *(str(tmp_path / d) for d in ("IN", "OUT", "result")),
    ]
    outcome = CliRunner().invoke(main, args)
    return outcome, {p.name: p.read_text() for p in (tmp_path / "result").iterdir()}


def test_after_call_gene_dropped_from_every_file_passes(tmp_path):
    out = {name: drop_s1_2(text) for name, text in GENES.items()}
    outcome, result = run_call(tmp_path, out)
    assert outcome.exit_code == 0
    assert result == out


def test_after_call_gene_dropped_from_faa_only_fails(tmp_path):
    out = dict(GENES, **{"A_called_genes.faa": drop_s1_2(GENES["A_called_genes.faa"])})
    outcome, result = run_call(tmp_path, out)
    message = str(outcome.exception)
    assert outcome.exit_code != 0 and "Hook my_hook (after_call)" in message
    assert "s1_2" in message and "drop a gene from every file" in message
    assert result == {}


def test_after_call_extras_pass_unread_but_a_stray_file_fails(tmp_path):
    (tmp_path / "OUT/extras").mkdir(parents=True)
    (tmp_path / "OUT/extras/stats.tsv").write_text("anything\n")
    outcome, result = run_call(tmp_path, GENES)
    assert outcome.exit_code == 0
    assert result == GENES
    (tmp_path / "OUT/stats.tsv").write_text("anything\n")
    for f in (tmp_path / "result").iterdir():
        f.unlink()
    outcome, result = run_call(tmp_path, GENES)
    assert "it wrote files DRAM doesn't read (stats.tsv)" in str(outcome.exception)
    assert result == {}


def test_after_call_new_gene_fails(tmp_path):
    out = {
        name: text + (">s9_1\nM\n" if name.endswith(".faa") else "")
        for name, text in GENES.items()
    }
    outcome, _ = run_call(tmp_path, out)
    assert outcome.exit_code != 0 and "genes DRAM didn't call (s9_1)" in str(
        outcome.exception
    )


# custom_search: a batch of genomes' .faa; OUT/<stem>.tsv each
def run_custom(tmp_path, out):
    for d in ("IN", "OUT", "result"):
        (tmp_path / d).mkdir()
    (tmp_path / "IN/A_called_genes.faa").write_text(GENES["A_called_genes.faa"])
    (tmp_path / "IN/B_called_genes.faa").write_text(">s2_1 # 1 # 9 # 1 # ID=1_1\nMK\n")
    for name, text in out.items():
        (tmp_path / "OUT" / name).write_text(text)
    args = [
        "custom_search",
        "demo",
        *(str(tmp_path / d) for d in ("IN", "OUT", "result")),
    ]
    outcome = CliRunner().invoke(main, args)
    return outcome, {p.name: p.read_text() for p in (tmp_path / "result").iterdir()}


def test_custom_search_hits_become_combine_files(tmp_path):
    outcome, result = run_custom(
        tmp_path,
        {
            "A_called_genes.tsv": "query_id\tdemo_id\tdemo_bitScore\ns1_2\tX1\t50\n",
            "B_called_genes.tsv": "query_id\tdemo_id\n",
        },
    )
    assert outcome.exit_code == 0, outcome.output
    assert result == {
        "A___demo_hits.csv": "query_id,demo_id,demo_bitScore\ns1_2,X1,50\n",
        "B___demo_hits.csv": "query_id,demo_id\n",
    }


def test_custom_search_contract_failures_name_the_search(tmp_path):
    outcome, result = run_custom(
        tmp_path,
        {
            "A_called_genes.tsv": "query_id\tdemo_id\tscore\ns9_9\tX1\t1\n",
            "notes.txt": "",
        },
    )
    message = str(outcome.exception)
    assert outcome.exit_code != 0 and "Custom Search demo broke its contract" in message
    for part in ("notes.txt", "B_called_genes.tsv", "score", "s9_9"):
        assert part in message
    assert result == {}


def test_custom_search_without_its_id_column_fails(tmp_path):
    outcome, _ = run_custom(
        tmp_path,
        {
            "A_called_genes.tsv": "query_id\tdemo_x\n",
            "B_called_genes.tsv": "query_id\tdemo_id\n",
        },
    )
    assert outcome.exit_code != 0 and "no demo_id column" in str(outcome.exception)


# gene_caller: a batch of genomes' contigs as <genome>.fa; OUT/<genome>.faa, .fna, .gff each
CALLED = {f"A{ext}": GENES[f"A_called_genes{ext}"] for ext in (".faa", ".fna", ".gff")}


def run_caller(tmp_path, out):
    for d in ("IN", "OUT", "result"):
        (tmp_path / d).mkdir(parents=True)
    (tmp_path / "IN/A.fa").write_text(">s1\nATGATGATG\n>s2\nATG\n")
    for name, text in out.items():
        (tmp_path / "OUT" / name).write_text(text)
    args = [
        "gene_caller",
        "custom",
        *(str(tmp_path / d) for d in ("IN", "OUT", "result")),
    ]
    outcome = CliRunner().invoke(main, args)
    return outcome, {p.name: p.read_text() for p in (tmp_path / "result").iterdir()}


def test_gene_caller_output_becomes_called_genes(tmp_path):
    outcome, result = run_caller(tmp_path, CALLED)
    assert outcome.exit_code == 0, outcome.output
    assert result == GENES


def test_gene_caller_missing_fna_record_fails(tmp_path):
    out = dict(CALLED, **{"A.fna": drop_s1_2(CALLED["A.fna"])})
    outcome, result = run_caller(tmp_path, out)
    message = str(outcome.exception)
    assert outcome.exit_code != 0 and "Gene Caller custom broke its contract" in message
    assert "A.fna has no record for genes in A.faa (s1_2)" in message
    assert result == {}


def test_gene_caller_contract_failures(tmp_path):
    out = dict(
        CALLED,
        **{
            "A.faa": CALLED["A.faa"]
            + ">s1_3 no positions\nM\n>s7_1 # 1 # 3 # 1 # ID=2_1\nM\n",
            "A.gff": "",
            "notes.txt": "",
        },
    )
    del out["A.fna"]
    outcome, _ = run_caller(tmp_path, out)
    message = str(outcome.exception)
    for part in ("notes.txt", "no A.fna"):
        assert part in message
    out["A.fna"] = CALLED["A.fna"]
    del out["notes.txt"]
    outcome, _ = run_caller(tmp_path / "again", out)
    message = str(outcome.exception)
    for part in (
        "Prodigal's format (s1_3 no positions)",
        "for a contig in A.fa (s7_1)",
        "A.gff has no ID=",
    ):
        assert part in message


EXTRA_ROWS = (
    "query_id\tinput_fasta\tcaller_product\ns1_1\tA\tkinase\ns1_trna1\tA\ttRNA-Met\n"
)


def test_gene_caller_extra_annotations_pass_through(tmp_path):
    outcome, result = run_caller(
        tmp_path, dict(CALLED, **{"extra_annotations.tsv": EXTRA_ROWS})
    )
    assert outcome.exit_code == 0, outcome.output
    assert result["extra_annotations.tsv"] == EXTRA_ROWS


def test_gene_caller_extra_annotations_need_keys_and_known_genomes(tmp_path):
    out = dict(CALLED, **{"extra_annotations.tsv": "query_id\tinput_fasta\nx\tZ\n"})
    outcome, _ = run_caller(tmp_path, out)
    assert "input_fasta values not in IN (Z)" in str(outcome.exception)
    out["extra_annotations.tsv"] = "query_id\tnote\n"
    outcome, _ = run_caller(tmp_path / "again", out)
    assert "extra_annotations.tsv has no input_fasta column" in str(outcome.exception)


def run_merge(tmp_path, extras):
    for d in ("IN", "OUT", "result"):
        (tmp_path / d).mkdir()
    (tmp_path / "IN/raw-annotations.tsv").write_text(BEFORE)
    for i, text in enumerate(extras):
        (tmp_path / f"OUT/extra{i}.tsv").write_text(text)
    args = [
        "gene_caller_extra",
        "custom",
        *(str(tmp_path / d) for d in ("IN", "OUT", "result")),
    ]
    outcome = CliRunner().invoke(main, args)
    result = tmp_path / "result/raw-annotations.tsv"
    return outcome, pl.read_csv(
        result, separator="\t", infer_schema=False
    ) if result.exists() else None


def test_gene_caller_extra_annotations_merge_every_batch(tmp_path):
    outcome, table = run_merge(
        tmp_path,
        [
            "query_id\tinput_fasta\tcaller_product\ng1\tA\tkinase\nt1\tA\ttRNA\n",
            "query_id\tinput_fasta\tcaller_note\ng3\tB\tpartial\n",
        ],
    )
    assert outcome.exit_code == 0, outcome.output
    rows = {r["query_id"]: r for r in table.iter_rows(named=True)}
    assert set(rows) == {"g1", "g2", "g3", "t1"}
    assert (
        rows["g1"]["caller_product"] == "kinase" and rows["g1"]["kofam_id"] == "K00001"
    )
    assert (
        rows["t1"]["caller_product"] == "tRNA"
        and rows["g3"]["caller_note"] == "partial"
    )


def test_gene_caller_extra_annotations_may_not_repeat_columns(tmp_path):
    outcome, table = run_merge(
        tmp_path, ["query_id\tinput_fasta\tkofam_id\ng1\tA\tK9\n"]
    )
    message = str(outcome.exception)
    assert "Gene Caller custom broke its contract" in message and "kofam_id" in message
    assert table is None


def test_gene_caller_without_extra_annotations_keeps_raw_annotations(tmp_path):
    outcome, table = run_merge(tmp_path, [])
    assert outcome.exit_code == 0 and table.height == 3


# after_refine: Refine's folders
def run_refine(tmp_path, out):
    for d in ("IN/SUMMARIZE", "OUT", "result"):
        (tmp_path / d).mkdir(parents=True)
    (tmp_path / "IN/SUMMARIZE/topic_summary.tsv").write_text("gene_id\tA\nD1\t1\n")
    for name, text in out.items():
        (tmp_path / "OUT" / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / "OUT" / name).write_text(text)
    args = [
        "after_refine",
        "my_hook",
        *(str(tmp_path / d) for d in ("IN", "OUT", "result")),
    ]
    outcome = CliRunner().invoke(main, args)
    result = tmp_path / "result"
    return outcome, {
        str(p.relative_to(result)): p.read_text()
        for p in result.rglob("*")
        if p.is_file()
    }


def test_after_refine_edited_table_and_extras_pass(tmp_path):
    edited = {"SUMMARIZE/topic_summary.tsv": "gene_id\tA\tnote\nD1\t1\tx\n"}
    outcome, result = run_refine(tmp_path, dict(edited, **{"extras/stats.tsv": "n\n"}))
    assert outcome.exit_code == 0
    assert result == edited


def test_after_refine_dropped_or_moved_table_fails(tmp_path):
    outcome, result = run_refine(tmp_path, {"topic_summary.tsv": "gene_id\n"})
    message = str(outcome.exception)
    assert outcome.exit_code != 0 and "Hook my_hook (after_refine)" in message
    assert "it wrote no SUMMARIZE/topic_summary.tsv" in message
    assert "files DRAM doesn't read (topic_summary.tsv)" in message
    assert result == {}
