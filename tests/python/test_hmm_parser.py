"""hmm_parser.py on OWC against the mini databases.

Expected hits were recorded with the full databases/ (the HMM minis reproduce them
exactly, see tests/data/db/README.md). Bit scores and IDs only, never e-values.
"""

import csv

import pytest

from conftest import DB, DUMMY_SHEET, search_hmm


def rows(paths, db_name):
    return sorted(
        (r["query_id"], r[f"{db_name}_id"], float(r[f"{db_name}_full_bitScore"]))
        for path in paths
        for r in csv.DictReader(open(path))
    )


def test_kofam_threshold_and_ec(kofam_hits):
    assert rows(kofam_hits, "kofam") == sorted(
        [
            ("OWC_0000_k121_3157_3", "K03388", 1131.2),
            ("OWC_0000_k121_3157_4", "K00441", 320.1),
            ("OWC_0000_k121_3157_5", "K08264", 316.6),
            ("OWC_0000_k121_3157_2", "K14127", 250.7),
            ("OWC_0001_k121_21365628_14", "K24689", 309.1),
            ("OWC_0001_k121_21365628_5", "K01990", 306.6),
            ("OWC_0001_k121_21365628_11", "K09711", 243.8),
            ("OWC_0001_k121_21365628_8", "K05770", 27.1),
        ]
    )
    ec = {
        r["query_id"]: r["kofam_EC"]
        for path in kofam_hits
        for r in csv.DictReader(open(path))
    }
    # partial ECs (1.12.99.-) are kept, as the ko_list definition gives them
    assert ec["OWC_0000_k121_3157_2"] == "EC:1.12.99.-; EC:1.8.98.5; EC:1.8.98.6"
    assert ec["OWC_0001_k121_21365628_8"] == ""


def test_vogdb_without_info_sheet(vogdb_hits):
    assert rows(vogdb_hits, "vogdb") == sorted(
        [
            ("OWC_0000_k121_43717_3", "VOG26141", 16.2),
            ("OWC_0000_k121_3157_5", "VOG07568", 15.2),
            ("OWC_0001_k121_21365628_5", "VOG19828", 74.3),
            ("OWC_0001_k121_21365628_9", "VOG09693", 28.4),
            ("OWC_0001_k121_21365628_2", "VOG00027", 20.6),
        ]
    )


def test_vogdb_annotations_describe_hits(tmp_path, vogdb_hits):
    # VOGdb's own sheet has no `description` column: its consensus description is used
    vogdb = DB / "vogdb"
    hits = search_hmm(tmp_path, "vogdb", vogdb, vogdb / "vog_annotations_latest.tsv")
    assert rows(hits, "vogdb") == rows(vogdb_hits, "vogdb")
    sheet = {
        r["#GroupName"]: r["ConsensusFunctionalDescription"]
        for r in csv.DictReader(
            open(vogdb / "vog_annotations_latest.tsv"), delimiter="\t"
        )
    }
    found = [r for path in hits for r in csv.DictReader(open(path))]
    assert all(r["vogdb_description"] == sheet[r["vogdb_id"]] for r in found)


@pytest.mark.parametrize(
    "db_name, folder, sheet",
    [
        ("camper", "camper_hmm", "camper_hmm_scores.tsv"),
        ("dram_db", "dram_db", "dram_db_scores.tsv"),
        ("cant_hyd", "canthyd_hmm", "cant_hyd_HMM_scores.tsv"),
    ],
)
def test_no_passing_hit_writes_nothing(tmp_path, db_name, folder, sheet):
    # OWC scores below these databases' thresholds (or has no hit), so the search
    # runs and the parser writes no file
    assert search_hmm(tmp_path, db_name, DB / folder, DB / folder / sheet) == []
    assert (tmp_path / "OWC_0000_hmmsearch.out").exists()


def test_descriptions_only_sheet_keeps_coverage_filter(tmp_path, vogdb_hits):
    # A custom database's sheet may give descriptions without cut-off columns:
    # hits are kept as with no sheet, and get the sheet's descriptions.
    sheet = tmp_path / "descriptions.tsv"
    sheet.write_text(
        "id\tdescription\n"
        + "".join(f"{v}\tfrom the sheet\n" for v in ["VOG00027", "VOG19828"])
    )
    hits = search_hmm(tmp_path / "out", "vogdb", DB / "vogdb", sheet)
    assert rows(hits, "vogdb") == rows(vogdb_hits, "vogdb")
    described = {
        r["vogdb_id"]: r["vogdb_description"]
        for path in hits
        for r in csv.DictReader(open(path))
    }
    assert described["VOG00027"] == "from the sheet"
    assert described["VOG07568"] == ""


def test_profiles_own_descriptions_fill_what_the_sheet_lacks(tmp_path):
    custom = DB / "custom"

    def described(name, sheet):
        hits = search_hmm(tmp_path / name, "mine", custom / "my_gathering.hmm", sheet)
        rows = [r for path in hits for r in csv.DictReader(open(path))]
        return {r["mine_id"]: r["mine_description"] for r in rows}

    own = described("no_sheet", DUMMY_SHEET)
    assert own["FlpD"] == "Methyl-viologen-reducing hydrogenase, delta subunit"
    assert own["ABC_tran"] == "ABC transporter"

    sheet = tmp_path / "descriptions.tsv"
    sheet.write_text("id\tdescription\nFlpD\tfrom the sheet\nABC_tran\t\n")
    both = described("sheet", sheet)
    assert both["FlpD"] == "from the sheet"
    assert both["ABC_tran"] == "ABC transporter"


def columns(paths):
    return {c for path in paths for c in next(csv.reader(open(path)))}


def test_extra_columns_publishes_the_sheets_other_columns(tmp_path, vogdb_hits):
    vogdb = DB / "vogdb"
    sheet = vogdb / "vog_annotations_latest.tsv"
    hits = search_hmm(tmp_path, "vogdb", vogdb, sheet, extra_columns=True)
    assert rows(hits, "vogdb") == rows(vogdb_hits, "vogdb")
    category = {
        r["vogdb_id"]: r["vogdb_FunctionalCategory"]
        for path in hits
        for r in csv.DictReader(open(path))
    }
    assert category["VOG00027"] == "XhXs"
    assert all(category.values())


def test_extra_columns_leaves_out_the_cut_offs_and_the_searchs_own_columns(tmp_path):
    # `ids` and `full_bitScore` would be named like columns the search writes itself
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(
        "id\tscore_type\tthreshold\tdefinition\tclass\tids\tfull_bitScore\n"
        "VOG19828\tfull\t70\ta glutaredoxin\tXr\tmine\t1\n"
    )
    args = ("vogdb", DB / "vogdb", sheet)
    found = search_hmm(tmp_path / "on", *args, extra_columns=True)
    by_id = {r["vogdb_id"]: r for path in found for r in csv.DictReader(open(path))}
    assert by_id["VOG19828"]["vogdb_class"] == "Xr"
    assert by_id["VOG19828"]["vogdb_description"] == "a glutaredoxin"
    assert "VOG19828" in by_id["VOG19828"]["vogdb_ids"]
    assert float(by_id["VOG19828"]["vogdb_full_bitScore"]) == 74.3
    own = columns(search_hmm(tmp_path / "off", *args))
    assert columns(found) - own == {"vogdb_class"}
    assert not {"vogdb_threshold", "vogdb_score_type", "threshold", "score_type"} & own


def test_kofam_publishes_none_of_the_ko_lists_other_columns(kofam_hits):
    assert columns(kofam_hits) == {
        "query_id",
        "start_position",
        "stop_position",
        "strandedness",
        "kofam_id",
        "kofam_ids",
        "kofam_acc",
        "kofam_full_bitScore",
        "kofam_domain_bitScore",
        "kofam_description",
        "kofam_EC",
    }


def test_a_sheet_without_descriptions_leaves_them_to_the_profiles(tmp_path):
    # `class` is a column of the user's own, not the description; ABC_tran has no level
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text("id\tlevel\tclass\nFlpD\t3\tredox\nABC_tran\t\ttransport\n")
    profiles = DB / "custom" / "my_gathering.hmm"
    hits = search_hmm(tmp_path / "out", "mine", profiles, sheet, extra_columns=True)
    found = {r["mine_id"]: r for path in hits for r in csv.DictReader(open(path))}
    flpd = found["FlpD"]
    assert (
        flpd["mine_description"]
        == "Methyl-viologen-reducing hydrogenase, delta subunit"
    )
    assert (flpd["mine_class"], flpd["mine_level"]) == ("redox", "3")
    assert (found["ABC_tran"]["mine_class"], found["ABC_tran"]["mine_level"]) == (
        "transport",
        "",
    )


def test_extra_columns_leaves_out_the_ranks(tmp_path):
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text(
        "id\tA_rank\tB_rank\tscore_type\tdescription\tclass\n"
        "VOG19828\t100\t70\tfull\ta glutaredoxin\tXr\n"
    )
    hits = search_hmm(tmp_path, "vogdb", DB / "vogdb", sheet, extra_columns=True)
    hits_columns = columns(hits)
    assert {"vogdb_class", "vogdb_score_rank"} <= hits_columns
    assert not {"vogdb_A_rank", "vogdb_B_rank", "A_rank", "B_rank"} & hits_columns
