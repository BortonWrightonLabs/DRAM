import contextlib
import csv
import shutil
from pathlib import Path
import sys
import tempfile
import unittest

from click.testing import CliRunner
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))

# Importing opens combine_annotations.log in the cwd (the pipeline publishes it),
# so import from a temp dir to keep the log out of the repo.
_log_dir = tempfile.TemporaryDirectory()
with contextlib.chdir(_log_dir.name):
    from combine_annotations import combine_annotations, describe_hmm_hits


class RgiAnnotationTests(unittest.TestCase):
    def test_rgi_annotations_join_called_genes(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            genes = root / "genes"
            rgi = root / "rgi"
            genes.mkdir()
            rgi.mkdir()
            (genes / "sample_called_genes.faa").write_text(
                ">sample_scaffold_1 # 1 # 9 # 1\nMKK\n"
                ">sample_scaffold_2 # 10 # 18 # -1\nMAA\n"
            )
            with (rgi / "sample.txt").open("w") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(
                    [
                        "ORF_ID",
                        "Contig",
                        "Best_Hit_Bitscore",
                        "Best_Hit_ARO",
                        "ARO",
                        "Drug Class",
                        "Resistance Mechanism",
                        "AMR Gene Family",
                    ]
                )
                writer.writerow(
                    [
                        "sample_scaffold_1_1 # 1 # 9 # 1",
                        "sample_scaffold_1",
                        "792.341",
                        "adeF",
                        "3000777",
                        "fluoroquinolone; tetracycline",
                        "antibiotic efflux",
                        "RND antibiotic efflux pump",
                    ]
                )
            output = root / "annotations.tsv"
            result = CliRunner().invoke(
                combine_annotations,
                [
                    "--genes_dir",
                    str(genes),
                    "--rgi_dir",
                    str(rgi),
                    "--output",
                    str(output),
                ],
            )
            self.assertEqual(result.exit_code, 0, result.output)
            frame = pl.read_csv(output, separator="\t", infer_schema=False)
            self.assertEqual(frame.height, 2)
            hit, missing = frame.to_dicts()
            self.assertEqual(hit["query_id"], "sample_scaffold_1")
            self.assertEqual(hit["input_fasta"], "sample")
            self.assertEqual(float(hit["rgi_best_hit_bitscore"]), 792.341)
            self.assertEqual(hit["rgi_aro"], "3000777")
            self.assertEqual(hit["rgi_best_hit_aro"], "adeF")
            self.assertEqual(hit["rgi_drug_class"], "fluoroquinolone; tetracycline")
            self.assertEqual(hit["rgi_resistance_mechanism"], "antibiotic efflux")
            self.assertEqual(hit["rgi_amr_gene_family"], "RND antibiotic efflux pump")
            self.assertIsNone(missing["rgi_aro"])
            self.assertIsNone(missing["rgi_best_hit_aro"])
            (rgi / "sample.txt").write_text(
                (rgi / "sample.txt").read_text().splitlines()[0] + "\n"
            )
            for rgi_path in [rgi, root / "disabled"]:
                with self.subTest(rgi_path=rgi_path):
                    result = CliRunner().invoke(
                        combine_annotations,
                        [
                            "--genes_dir",
                            str(genes),
                            "--rgi_dir",
                            str(rgi_path),
                            "--output",
                            str(output),
                        ],
                    )
                    self.assertEqual(result.exit_code, 0, result.output)
                    frame = pl.read_csv(output, separator="\t")
                    self.assertEqual(frame.height, 2)
                    if "rgi_aro" in frame.columns:
                        self.assertEqual(frame["rgi_aro"].null_count(), 2)


def test_owc_hits_join_called_genes(tmp_path, kofam_hits, vogdb_hits):
    from conftest import OWC
    from utils.columns import order_columns

    result, output = combine_owc(tmp_path, kofam_hits + vogdb_hits)
    assert result.exit_code == 0, result.output
    with open(output) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == order_columns(reader.fieldnames)
        combined = {r["query_id"]: r for r in reader}

    with open(OWC / "annotation/dram1_informed_annotations.tsv") as handle:
        dram1 = {r["query_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    assert combined.keys() == dram1.keys()  # every called gene, hit or not
    for gene, r in combined.items():
        assert (r["start_position"], r["stop_position"], r["strandedness"]) == (
            dram1[gene]["start_position"],
            dram1[gene]["end_position"],
            dram1[gene]["strandedness"],
        )

    for db, paths in [("kofam", kofam_hits), ("vogdb", vogdb_hits)]:
        expected = {
            r["query_id"]: r[f"{db}_id"]
            for path in paths
            for r in csv.DictReader(open(path))
        }
        assert {g: r[f"{db}_id"] for g, r in combined.items() if r[f"{db}_id"]} == (
            expected
        )


def combine_owc(tmp_path, hits, *args):
    """combine_annotations on the OWC called genes and `hits`; the result."""
    from conftest import OWC

    annotations = tmp_path / "annotations"
    annotations.mkdir(exist_ok=True)
    for path in hits:
        shutil.copy(path, annotations)
    # numbered, so one test can compare two runs in the same tmp_path
    output = tmp_path / f"raw-annotations{len(list(tmp_path.glob('raw-*')))}.tsv"
    result = CliRunner().invoke(
        combine_annotations,
        [
            "--annotations_dir",
            str(annotations),
            "--genes_dir",
            str(OWC / "called_genes"),
        ]
        + ["--output", str(output), *args],
    )
    return result, output


def read_tsv(output):
    return pl.read_csv(output, separator="\t", infer_schema_length=None)


def test_gene_mapping_attached_as_sample_columns(tmp_path, kofam_hits, vogdb_hits):
    from conftest import OWC

    hits = kofam_hits + vogdb_hits
    _, plain = combine_owc(tmp_path, hits)
    result, mapped = combine_owc(
        tmp_path, hits, "--mapping", str(OWC / "mapping_genes.tsv")
    )
    assert result.exit_code == 0, result.output
    plain, mapped = read_tsv(plain), read_tsv(mapped)
    assert mapped.columns == plain.columns + ["sample:S1", "sample:S2"]
    assert mapped.drop("sample:S1", "sample:S2").equals(plain)
    genes = {r["query_id"]: r for r in mapped.iter_rows(named=True)}
    assert (
        genes["OWC_0000_k121_3157_2"]["sample:S1"],
        genes["OWC_0000_k121_3157_2"]["sample:S2"],
    ) == (5.0, 0.0)
    assert genes["OWC_0001_k121_21365628_13"]["sample:S1"] == 1.5
    assert genes["OWC_0000_k121_3157_4"]["sample:S1"] is None  # not in the mapping


def test_genome_mapping_repeats_on_each_gene(tmp_path, kofam_hits, vogdb_hits):
    mapping = tmp_path / "genomes.tsv"
    mapping.write_text("genome\tS1\nOWC_0000\t3\nOWC_0001\t4\n")
    result, output = combine_owc(
        tmp_path, kofam_hits + vogdb_hits, "--mapping", str(mapping)
    )
    assert result.exit_code == 0, result.output
    by_genome = (
        read_tsv(output).group_by("input_fasta").agg(pl.col("sample:S1").unique())
    )
    assert dict(by_genome.rows()) == {"OWC_0000": [3.0], "OWC_0001": [4.0]}


def test_mapping_matching_nothing_fails(tmp_path, kofam_hits, vogdb_hits):
    mapping = tmp_path / "nothing.tsv"
    mapping.write_text("Geneid\tS1\nnot_a_gene\t1\n")
    result, output = combine_owc(
        tmp_path, kofam_hits + vogdb_hits, "--mapping", str(mapping)
    )
    assert result.exit_code != 0
    assert "not_a_gene" in str(result.exception)
    assert not output.exists()


if __name__ == "__main__":
    unittest.main()


def test_scaffold_length_from_the_called_contigs(tmp_path):
    # renamed contigs, as --rename writes them; a FASTA wrapped over two lines
    genes, contigs = tmp_path / "genes", tmp_path / "contigs"
    genes.mkdir()
    contigs.mkdir()
    (genes / "g1_called_genes.faa").write_text(
        ">g1_c1_1 # 1 # 9 # 1\nMKK\n>g1_c2_1 # 1 # 6 # -1\nMA\n"
    )
    (contigs / "g1_2500.fa").write_text(">g1_c1 a description\nACGT\nACG\n>g1_c2\nAC\n")
    output = tmp_path / "out.tsv"
    result = CliRunner().invoke(
        combine_annotations,
        ["--genes_dir", str(genes), "--contigs_dir", str(contigs)]
        + ["--contigs_suffix", "_2500.fa", "--output", str(output)],
    )
    assert result.exit_code == 0, result.output
    frame = read_tsv(output)
    assert dict(frame.select("scaffold", "scaffold_length").rows()) == {
        "c1": 7,
        "c2": 2,
    }


def test_undescribed_hmm_hits_take_dram_rules_descriptions():
    described = describe_hmm_hits(
        pl.DataFrame(
            {
                "query_id": ["g1", "g2", "g3"],
                # HMM searches: the lookup ignores case, and fills only gaps
                "dram_db_id": ["pmoa_gamma", "NO_SUCH_PROFILE", None],
                "dram_db_full_bitScore": [90.0, 80.0, None],
                "sulfur_id": ["SoxY", "SoxY", None],
                "sulfur_full_bitScore": [90.0, 80.0, None],
                "sulfur_description": ["its own", None, None],
                "vogdb_id": ["VOG00001", None, None],
                "vogdb_full_bitScore": [90.0, None, None],
                # not an HMM search
                "kegg_id": ["K00001", None, None],
                "kegg_bitScore": [90.0, None, None],
            }
        )
    )
    assert "methane monooxygenase" in described["dram_db_description"][0]
    assert described["dram_db_description"][1:].to_list() == [None, None]
    assert described["sulfur_description"][0] == "its own"
    assert "SoxY" in described["sulfur_description"][1]
    assert not {"vogdb_description", "kegg_description"} & set(described.columns)


def test_a_column_that_starts_numeric_and_turns_to_text_is_read(tmp_path):
    # as a database sheet's class column can: 300 hits of class 3, then 3A
    hits = tmp_path / "hits"
    hits.mkdir()
    classes = ["3"] * 300 + ["3A"]
    (hits / "g___formatted_mine_hits.csv").write_text(
        "query_id,mine_id,mine_class\n"
        + "".join(f"g_1_{i},p,{c}\n" for i, c in enumerate(classes))
    )
    output = tmp_path / "out.tsv"
    result = CliRunner().invoke(
        combine_annotations, ["--annotations_dir", str(hits), "--output", str(output)]
    )
    assert result.exit_code == 0, result.exception
    assert sorted(read_tsv(output)["mine_class"]) == classes


def combine_genes(tmp_path, genes):
    """Combine called genes alone: {genome: faa text}."""
    folder = tmp_path / "genes"
    folder.mkdir()
    for genome, faa in genes.items():
        (folder / f"{genome}_called_genes.faa").write_text(faa)
    output = tmp_path / "out.tsv"
    result = CliRunner().invoke(
        combine_annotations, ["--genes_dir", str(folder), "--output", str(output)]
    )
    return result, output


def test_contig_names_the_genome_and_scaffold(tmp_path):
    # g1 renamed, g2 not, both with a contig c1
    result, output = combine_genes(
        tmp_path,
        {"g1": ">g1_c1_1 # 1 # 9 # 1\nMKK\n", "g2": ">c1_1 # 1 # 9 # 1\nMKK\n"},
    )
    assert result.exit_code == 0, result.output
    frame = read_tsv(output)
    assert sorted(frame.select("input_fasta", "scaffold", "contig").rows()) == [
        ("g1", "c1", "g1_c1"),
        ("g2", "c1", "g2_c1"),
    ]


def test_two_contigs_joined_to_one_name_stop_combine(tmp_path):
    result, output = combine_genes(
        tmp_path,
        {"A_B": ">C_1 # 1 # 9 # 1\nMKK\n", "A": ">B_C_1 # 1 # 9 # 1\nMKK\n"},
    )
    assert result.exit_code != 0
    assert "(A, B_C), (A_B, C)" in str(result.exception) + result.output
    assert not output.exists()


def test_a_genome_name_only_prefixes_a_contig_with_an_underscore(tmp_path):
    result, output = combine_genes(
        tmp_path, {"S1": ">S11_1 # 1 # 9 # 1\nMKK\n>S1_1_1 # 1 # 9 # 1\nMKK\n"}
    )
    assert result.exit_code == 0, result.output
    assert sorted(read_tsv(output).select("scaffold", "contig").rows()) == [
        ("1", "S1_1"),
        ("S11", "S1_S11"),
    ]


def test_two_contigs_of_one_genome_given_one_name_stop_combine(tmp_path):
    # unrenamed: S1_c1 is named as if renamed, and c1 joins to the same name
    result, output = combine_genes(
        tmp_path, {"S1": ">S1_c1_1 # 1 # 9 # 1\nMKK\n>c1_1 # 1 # 9 # 1\nMKK\n"}
    )
    assert result.exit_code != 0
    assert "S1_c1" in result.output
    assert not output.exists()
