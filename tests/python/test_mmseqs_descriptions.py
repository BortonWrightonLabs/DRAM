import contextlib
import importlib.util
import io
from pathlib import Path
import tempfile
import unittest

import pandas as pd
import pytest


spec = importlib.util.spec_from_file_location(
    "mmseqs_add_descriptions",
    Path(__file__).resolve().parents[2] / "bin/mmseqs_add_descriptions.py",
)
descriptions = importlib.util.module_from_spec(spec)
spec.loader.exec_module(descriptions)


class KeggDescriptionTests(unittest.TestCase):
    def test_header_and_legacy_orthologies(self):
        for header in (
            "aaa:Acav_0001 protein DnaA; K02313; dnaA",
            "aaa:Acav_0001 (K02313) dnaA; protein",
        ):
            with self.subTest(header=header):
                self.assertEqual(descriptions.extract_kegg_orthology(header), "K02313")

    def test_multiple_orthologies(self):
        self.assertEqual(
            descriptions.extract_kegg_orthology("gene (K00001/K00002); K00001"),
            "K00001/K00002",
        )

    def test_missing_or_invalid_orthologies(self):
        for header in (None, float("nan"), "", "protein K123456 AK00001 K00001x"):
            with self.subTest(header=header):
                self.assertIsNone(descriptions.extract_kegg_orthology(header))

    def test_ec_fields(self):
        self.assertEqual(
            descriptions.extract_kegg_EC(
                "enzyme [EC:1.18.1.7 2.3.4.5] [EC:1.18.1.7 3.4.21.-]"
            ),
            "EC:1.18.1.7; EC:2.3.4.5",
        )
        self.assertEqual(descriptions.extract_kegg_EC("protease [EC:3.4.21.-]"), "")
        for header in (None, "protein", "protein 1.2.3.4"):
            with self.subTest(header=header):
                self.assertIsNone(descriptions.extract_kegg_EC(header))

    def test_formatted_output_uses_metadata_then_header(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            raw = root / "hits.tsv"
            loci = root / "loci.tsv"
            metadata = root / "metadata.tsv"
            output = root / "output.csv"
            raw.write_text(
                "query\ttarget\tbits\ttheader\n"
                "q1\tgene1\t120\tgene1 enzyme; K00001 [EC:1.2.3.4]\n"
                "q2\tgene2\t80\tgene2 enzyme; K00002 [EC:2.3.4.5]\n"
            )
            loci.write_text(
                "query_id\tstart_position\tstop_position\nq1\t1\t90\nq2\t91\t180\n"
            )
            metadata.write_text(
                "id\tdescription\tA_rank\tB_rank\n"
                "gene1\tcurated (K99999) enzyme [EC:9.8.7.6]\t100\t60\n"
            )
            for info, expected in (
                ("NULL", ["K00001", "K00002"]),
                (metadata, ["K99999", "K00002"]),
            ):
                with (
                    self.subTest(metadata=info),
                    contextlib.redirect_stdout(io.StringIO()),
                ):
                    descriptions.main("sample", "kegg", info, 60, loci, raw, output)
                    result = pd.read_csv(output)
                    self.assertEqual(result["kegg_id"].tolist(), expected)
                    self.assertEqual(
                        result["kegg_gene_name"].tolist(), ["gene1", "gene2"]
                    )
                    self.assertEqual(result["kegg_bitScore"].tolist(), [120, 80])
                    self.assertEqual(result.loc[1, "kegg_EC"], "EC:2.3.4.5")
                    self.assertNotIn("theader", result)
                    if info != "NULL":
                        self.assertEqual(result.loc[0, "kegg_EC"], "EC:9.8.7.6")
                        self.assertEqual(result.loc[0, "kegg_rank"], "A")


# CAMPER's score table in older database folders, and as CAMPER publishes it now
CAMPER_TABLES = {
    "older": (
        "query_id\tA_rank\tB_rank\tscore_type\tdescription\tblast_name\n"
        "D00018\t200\t120\tfull\tCarA transferase\tD00018;CarA\n"
    ),
    "current": (
        "blast_name\tA_rank\tB_rank\tscore_type\tdefinition\tID_for_distillate\n"
        "D00018;CarA\t200\t120\tfull\tCarA transferase\tD00018\n"
    ),
}


def add_descriptions(folder, db_name, table, hits):
    """The formatted hits, or None if none is left. hits: (gene, target, bits)."""
    (folder / "table.tsv").write_text(table)
    (folder / "hits.tsv").write_text(
        "query\ttarget\tbits\ttheader\n"
        + "".join(f"{gene}\t{t}\t{bits}\t{t} header\n" for gene, t, bits in hits)
    )
    (folder / "loci.tsv").write_text(
        "query_id\tstart_position\tstop_position\n"
        + "".join(f"{gene}\t1\t90\n" for gene, _, _ in hits)
    )
    output = folder / "output.csv"
    descriptions.main(
        "sample",
        db_name,
        folder / "table.tsv",
        60,
        folder / "loci.tsv",
        folder / "hits.tsv",
        output,
    )
    return pd.read_csv(output) if output.exists() else None


@pytest.mark.parametrize("table", CAMPER_TABLES.values(), ids=CAMPER_TABLES)
def test_camper_hits_get_their_accession_and_rank(tmp_path, table):
    hits = [("q1", "D00018;CarA", 300), ("q2", "D00018;CarA", 120)]
    hits.append(("q3", "D00018;CarA", 72))
    found = add_descriptions(tmp_path, "camper_mmseqs", table, hits)
    columns = ["query_id", "camper_mmseqs_id", "camper_mmseqs_rank"]
    assert found[columns].values.tolist() == [
        ["q1", "D00018", "A"],
        ["q2", "D00018", "B"],
    ]
    assert set(found["camper_mmseqs_description"]) == {"CarA transferase"}
    # the accession is in camper_mmseqs_id only
    assert [c for c in found if (found[c] == "D00018").all()] == ["camper_mmseqs_id"]


def test_no_hit_reaching_its_b_rank_writes_nothing(tmp_path):
    hits = [("q1", "D00018;CarA", 72)]
    table = CAMPER_TABLES["current"]
    assert add_descriptions(tmp_path, "camper_mmseqs", table, hits) is None


def test_ranked_databases_drop_hits_below_their_lowest_rank(tmp_path):
    # CANT-HYD, whose table lacks a few of its targets: nothing says their hits are too weak
    table = (
        "blast_name\tA_rank\tB_rank\tscore_type\tdescription\n"
        "BAC0001\t200\t120\tfull\tabeM\nBAC0002\t200\t\tfull\tno B rank\n"
    )
    hits = [("q1", "BAC0001", 130), ("q2", "BAC0001", 119), ("q3", "BAC0705", 70)]
    hits += [("q4", "BAC0002", 199), ("q5", "BAC0002", 200)]
    found = add_descriptions(tmp_path, "cant_hyd_mmseqs", table, hits)
    ranks = found.set_index("query_id")["cant_hyd_mmseqs_rank"].fillna("")
    assert ranks.to_dict() == {"q1": "B", "q3": "", "q5": "A"}


def test_a_table_without_b_ranks_keeps_hits_from_the_a_rank_up(tmp_path):
    table = "id\tA_rank\tdescription\nt1\t200\tone\n"
    hits = [("q1", "t1", 200), ("q2", "t1", 199)]
    found = add_descriptions(tmp_path, "mydb", table, hits)
    assert found[["query_id", "mydb_rank"]].values.tolist() == [["q1", "A"]]


if __name__ == "__main__":
    unittest.main()
