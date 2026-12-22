#!/usr/bin/env python
import os
from pathlib import Path

import click
import polars as pl
from skbio.io import read as read_sequence

import _dram_rules_path  # noqa: F401
from dram_rules.make_summarize import load_descriptions
from dram_rules.processing.process_annotations import join_mapping
from utils.columns import order_columns
from utils.logger import get_logger

FASTA_COLUMN = os.getenv("FASTA_COLUMN", "input_fasta")

logger = get_logger(filename=Path(__file__).stem)


def read_and_preprocess(
    path: Path, input_fasta: str, seperator=","
) -> pl.LazyFrame | None:
    # We design input fastas from intermediate steps to be named like:
    # "input_fasta___some_information_annotation_file.tsv"
    # input_fasta = input_fasta_from_filepath(path)
    try:
        # Types from every row: a database's own column can turn from numbers to text late in the file
        lf = pl.scan_csv(
            path, separator=seperator, infer_schema_length=None
        ).with_columns(pl.lit(input_fasta).alias(FASTA_COLUMN))
        # Validate here so we can log file-specific parse failures before the final collect.
        lf.collect_schema()
        return lf
    except Exception as e:
        logger.error(f"Error loading DataFrame for input_fasta {input_fasta}: {str(e)}")
        return None


def input_fasta_from_filepath(file_path: Path, splitter="___") -> str:
    return file_path.stem.split(splitter)[0]


def bit_score_expr(column_name: str) -> pl.Expr:
    return pl.col(column_name).fill_null(0)


def assign_rank_expr(columns: list[str]) -> pl.Expr:
    kegg_score = (
        bit_score_expr("kegg_bitScore") if "kegg_bitScore" in columns else pl.lit(0)
    )
    uniref_score = (
        bit_score_expr("uniref_bitScore") if "uniref_bitScore" in columns else pl.lit(0)
    )
    # Pfam is an HMM search, so its score is pfam_full_bitScore
    motif_checks = [
        bit_score_expr(column) > 60
        for column in ["pfam_full_bitScore", "dbcan_bitScore", "merops_bitScore"]
        if column in columns
    ]
    motif_expr = pl.any_horizontal(motif_checks) if motif_checks else pl.lit(False)

    return (
        pl.when(kegg_score > 350)
        .then(pl.lit("A"))
        .when(uniref_score > 350)
        .then(pl.lit("B"))
        .when((kegg_score > 60) | (uniref_score > 60))
        .then(pl.lit("C"))
        .when(motif_expr)
        .then(pl.lit("D"))
        .otherwise(pl.lit("E"))
        .alias("rank")
    )


def convert_bit_scores_to_numeric(lf: pl.LazyFrame) -> pl.LazyFrame:
    bit_score_columns = [
        col for col in lf.collect_schema().names() if "_bitScore" in col
    ]
    if not bit_score_columns:
        return lf
    return lf.with_columns(
        [
            pl.col(col).cast(pl.Float64, strict=False).alias(col)
            for col in bit_score_columns
        ]
    )


def input_fasta_from_genes_path(gene_faa) -> str:
    return Path(gene_faa).stem.split("_called_genes")[0]


# Genes are keyed on (input_fasta, query_id): query_id alone is not unique across
# genomes, because per-sample assemblers reuse contig names (MEGAHIT k141_*).
def count_motifs(gene_faa, motif="(C..CH)", genes_faa_dict=None):
    if genes_faa_dict is None:
        genes_faa_dict = dict()
    input_fasta_name = input_fasta_from_genes_path(gene_faa)
    for seq in read_sequence(gene_faa, format="fasta"):
        key = (input_fasta_name, seq.metadata["id"])
        genes_faa_dict.setdefault(key, {})["heme_regulatory_motif_count"] = len(
            list(seq.find_with_regex(motif))
        )
    return genes_faa_dict


# --rename prefixes each contig with "<genome>_"; the scaffold column is the contig without it.
def scaffold_name(contig, input_fasta):
    return contig.removeprefix(f"{input_fasta}_")


def scaffold_lengths(contigs, suffix) -> pl.DataFrame:
    """Each contig's length, from the FASTAs genes were called on (<genome><suffix>)."""
    rows = []
    for path in contigs:
        input_fasta = path.name.removesuffix(suffix)
        name = None
        with open(path, "rb") as handle:
            for line in handle:
                if line.startswith(b">"):
                    name = scaffold_name(line[1:].split()[0].decode(), input_fasta)
                    rows.append(
                        {
                            FASTA_COLUMN: input_fasta,
                            "scaffold": name,
                            "scaffold_length": 0,
                        }
                    )
                else:
                    rows[-1]["scaffold_length"] += len(line.strip())
    return pl.DataFrame(
        rows,
        schema={
            FASTA_COLUMN: pl.String,
            "scaffold": pl.String,
            "scaffold_length": pl.Int64,
        },
    )


def set_gene_data(gene_faa, genes_faa_dict=None):
    if genes_faa_dict is None:
        genes_faa_dict = dict()
    input_fasta_name = input_fasta_from_genes_path(gene_faa)
    for seq in read_sequence(gene_faa, format="fasta"):
        gene = genes_faa_dict.setdefault((input_fasta_name, seq.metadata["id"]), {})

        split_label = seq.metadata["id"].split("_")
        gene_position = split_label[-1]
        start_position, end_position, strandedness = seq.metadata["description"].split(
            "#"
        )[1:4]

        gene["scaffold"] = scaffold_name(
            seq.metadata["id"].removesuffix(f"_{gene_position}"), input_fasta_name
        )
        gene["gene_number"] = int(gene_position)
        gene["start_position"] = int(start_position)
        gene["stop_position"] = int(end_position)
        gene["strandedness"] = int(strandedness)
    return genes_faa_dict


def genes_dict_to_frame(genes_faa_dict: dict) -> pl.DataFrame:
    rows = []
    for (input_fasta, query_id), values in genes_faa_dict.items():
        row = {"query_id": query_id, FASTA_COLUMN: input_fasta}
        row.update(values)
        rows.append(row)
    return (
        pl.DataFrame(rows)
        if rows
        else pl.DataFrame(schema={"query_id": pl.String, FASTA_COLUMN: pl.String})
    )


def contig_names(genes: pl.DataFrame) -> pl.DataFrame:
    """Add `contig`, the genome and scaffold joined with _, unique across genomes as
    `scaffold` is not, for --fasta_column. Stops if two contigs would share a name."""
    if "scaffold" not in genes.columns:
        return genes
    genes = genes.with_columns(
        contig=pl.concat_str(FASTA_COLUMN, "scaffold", separator="_")
    )
    # A gene is <header>_<n>; compare headers, as two can share a scaffold name
    clashes = (
        genes.select(
            "contig", FASTA_COLUMN, header=pl.col("query_id").str.replace(r"_\d+$", "")
        )
        .unique()
        .filter(pl.len().over("contig") > 1)
        .sort("contig", FASTA_COLUMN)
    )
    if clashes.height:
        contig = clashes["contig"][0]
        pairs = ", ".join(
            f"({genome}, {header})"
            for _, genome, header in clashes.filter(contig=contig).iter_rows()
        )
        raise click.ClickException(
            f"Contigs (genome, FASTA header) {pairs} would all be named {contig}: the "
            "contig column is the genome and the header without --rename's prefix, "
            "joined with _. Rename the genomes or contigs so that no two get one name."
        )
    return genes


def describe_hmm_hits(annotations: pl.DataFrame) -> pl.DataFrame:
    """Fill the `<db>_description` an HMM search left empty (neither its sheet nor
    its profiles describe the hit) from dram-rules' Description Tables, which
    Summarize uses. Only HMM searches write `<db>_full_bitScore`."""
    suffix = "_full_bitScore"
    databases = [
        c.removesuffix(suffix) for c in annotations.columns if c.endswith(suffix)
    ]
    databases = [db for db in databases if f"{db}_id" in annotations.columns]
    if not databases:
        return annotations
    descriptions = load_descriptions([])
    for db in databases:
        column = f"{db}_description"
        found = annotations.select(
            pl.col(f"{db}_id")
            .cast(pl.String)
            .str.to_uppercase()
            .replace_strict(descriptions, default=None, return_dtype=pl.String)
            .alias(column)
        ).to_series()
        if column in annotations.columns:
            found = annotations[column].cast(pl.String).fill_null(found)
        elif found.null_count() == len(found):
            continue  # nothing describes this database: no empty column
        annotations = annotations.with_columns(found)
    return annotations


@click.command()
@click.option("--annotations_dir", help="Directory of annotation files")
@click.option("--genes_dir", help="Directory genes faa file paths from prodigal")
@click.option(
    "--dbcan_dir",
    help="Directory of run_dbcan hmm_results.tsv and sub_hmm_results.tsv",
)
@click.option(
    "--contigs_dir",
    help="Directory of the FASTAs genes were called on, for the scaffold_length column.",
)
@click.option(
    "--contigs_suffix",
    default=".fa",
    help="What follows the genome name in each --contigs_dir file name.",
)
@click.option("--output", help="Output file path for the combined annotations.")
@click.option("--rgi_dir", help="Directory of RGI TSV results (.txt files)")
@click.option(
    "--mapping",
    type=click.Path(exists=True, dir_okay=False),
    help="Mapping file of abundances per gene or genome, attached as Sample Columns.",
)
def combine_annotations(
    annotations_dir,
    genes_dir,
    dbcan_dir,
    output,
    rgi_dir=None,
    mapping=None,
    contigs_dir=None,
    contigs_suffix=".fa",
):
    """Combine annotation files with ranks and avoid duplicating specific columns."""
    annotations = sorted(Path(annotations_dir).glob("*")) if annotations_dir else []
    genes_faa = sorted(Path(genes_dir).glob("*")) if genes_dir else []
    dbcan_paths = (
        sorted(Path(dbcan_dir).glob("*dbCAN_hmm_results.tsv")) if dbcan_dir else []
    )
    dbcan_sub_paths = (
        sorted(Path(dbcan_dir).glob("*dbCANsub_hmm_results.tsv")) if dbcan_dir else []
    )
    rgi_paths = sorted(Path(rgi_dir).glob("*.txt")) if rgi_dir else []
    annotation_frames = [
        frame
        for frame in (
            read_and_preprocess(path, input_fasta=input_fasta_from_filepath(path))
            for path in annotations
        )
        if frame is not None
    ]
    if annotation_frames:
        combined_data_lf = pl.concat(annotation_frames, how="diagonal_relaxed")
    else:
        combined_data_lf = pl.LazyFrame(
            schema={"query_id": pl.String, FASTA_COLUMN: pl.String}
        )
    if genes_faa:
        genes_faa_dict = {}
        for gene_path in genes_faa:
            gene_path = str(gene_path)
            count_motifs(gene_path, "(C..CH)", genes_faa_dict=genes_faa_dict)
            set_gene_data(gene_path, genes_faa_dict)
        gene_lf = contig_names(genes_dict_to_frame(genes_faa_dict)).lazy()
        contigs = (
            sorted(Path(contigs_dir).glob(f"*{contigs_suffix}")) if contigs_dir else []
        )
        if contigs:
            gene_lf = gene_lf.join(
                scaffold_lengths(contigs, contigs_suffix).lazy(),
                how="left",
                on=[FASTA_COLUMN, "scaffold"],
            )
        gene_lf_cols = gene_lf.collect_schema().names()
        columns = [col for col in gene_lf_cols if col not in (FASTA_COLUMN, "query_id")]
        combined_data_lf = combined_data_lf.drop(columns, strict=False)
        # Use a full join so genes without hits remain in the output. Join on the
        # genome too: query_id alone is not unique across genomes.
        combined_data_lf = combined_data_lf.join(
            gene_lf, how="full", on=["query_id", FASTA_COLUMN], coalesce=True
        )
    if dbcan_paths:
        dbcan_lf = pl.concat(
            [
                frame
                for frame in (
                    read_and_preprocess(
                        path,
                        input_fasta=input_fasta_from_filepath(path, splitter="_dbCAN"),
                        seperator="\t",
                    )
                    for path in dbcan_paths
                )
                if frame is not None
            ],
            how="diagonal_relaxed",
        )
        dbcan_lf = dbcan_lf.select(
            pl.col(FASTA_COLUMN),
            pl.col("Target Name").alias("query_id"),
            pl.col("HMM Name").str.strip_suffix(".hmm").alias("dbcan_id"),
            pl.col("i-Evalue").alias("dbcan_i_Evalue"),
        )
        combined_data_lf = combined_data_lf.join(
            dbcan_lf, how="full", on=["query_id", FASTA_COLUMN], coalesce=True
        )
    if dbcan_sub_paths:
        dbcan_sub_lf = pl.concat(
            [
                frame
                for frame in (
                    read_and_preprocess(
                        path,
                        input_fasta=input_fasta_from_filepath(path, splitter="_dbCAN"),
                        seperator="\t",
                    )
                    for path in dbcan_sub_paths
                )
                if frame is not None
            ],
            how="diagonal_relaxed",
        )
        dbcan_sub_lf = dbcan_sub_lf.select(
            pl.col(FASTA_COLUMN),
            pl.col("Target Name").alias("query_id"),
            pl.col("Subfam Name").alias("dbcan_sub_id"),
            pl.col("Subfam Composition").alias("dbcan_sub_composition"),
            pl.col("Subfam EC").alias("dbcan_sub_ec"),
            pl.col("Substrate").alias("dbcan_sub_substrate"),
            pl.col("i-Evalue").alias("dbcan_sub_i_Evalue"),
        )
        combined_data_lf = combined_data_lf.join(
            dbcan_sub_lf, how="full", on=["query_id", FASTA_COLUMN], coalesce=True
        )

    if rgi_paths:
        rgi_columns = [
            "Best_Hit_Bitscore",
            "Best_Hit_ARO",
            "ARO",
            "Drug Class",
            "Resistance Mechanism",
            "AMR Gene Family",
        ]
        rgi_lf = pl.concat(
            [
                pl.scan_csv(path, separator="\t", infer_schema=False).select(
                    pl.lit(path.stem).alias(FASTA_COLUMN),
                    pl.col("Contig").alias("query_id"),
                    *[
                        (
                            pl.col(column).cast(pl.Float64, strict=False)
                            if column == "Best_Hit_Bitscore"
                            else pl.col(column)
                        ).alias(f"rgi_{column.lower().replace(' ', '_')}")
                        for column in rgi_columns
                    ],
                )
                for path in rgi_paths
            ],
            how="vertical",
        )
        combined_data_lf = combined_data_lf.join(
            rgi_lf, how="full", on=["query_id", FASTA_COLUMN], coalesce=True
        )

    combined_data_lf = convert_bit_scores_to_numeric(combined_data_lf)
    all_columns = combined_data_lf.collect_schema().names()
    aggregation_exprs = []
    for col in all_columns:
        if col in ["query_id", FASTA_COLUMN]:
            continue
        if col in ["Completeness", "Contamination", "taxonomy"]:
            aggregation_exprs.append(pl.col(col).max().alias(col))
        else:
            aggregation_exprs.append(pl.col(col).first(ignore_nulls=True).alias(col))
    combined_data_lf = combined_data_lf.group_by(["query_id", FASTA_COLUMN]).agg(
        aggregation_exprs
    )
    combined_data_lf = combined_data_lf.with_columns(
        assign_rank_expr(combined_data_lf.collect_schema().names())
    )
    combined_data = describe_hmm_hits(combined_data_lf.collect())

    combined_data = combined_data.select(order_columns(combined_data.columns))

    sort_columns = [
        col
        for col in [FASTA_COLUMN, "scaffold", "gene_number"]
        if col in combined_data.columns
    ]
    if sort_columns:
        combined_data = combined_data.sort(sort_columns)
    if mapping:
        combined_data = join_mapping(combined_data, mapping, "query_id", FASTA_COLUMN)

    combined_data.write_csv(output, separator="\t")
    logger.info(f"Combined annotations saved to {output}, with corrected gene numbers.")


if __name__ == "__main__":
    combine_annotations()
