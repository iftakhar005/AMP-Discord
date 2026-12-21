"""Unit tests on synthetic inputs (always run) and a check of the six real benchmark inputs (run when the
environment names them; see tests/README.md)."""

import gzip
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from boundcheck import chem, cli  # noqa: E402
from boundcheck.config import LayoutError, check_dataset_layout, list_layouts, load_layout  # noqa: E402
from boundcheck.match import build_items, evaluate, flag_unit_conversion, pair_class  # noqa: E402
from boundcheck.species import Canonicaliser  # noqa: E402

KKKK_MW = chem.peptide_mw("KKKKLLLL")


def mic(species, conc, unit, measure="MIC"):
    return {"activityMeasureGroup": {"name": measure}, "targetSpecies": {"name": species},
            "concentration": conc, "unit": {"name": unit}}


SNAPSHOT = [
    {"id": 1, "sequence": "ACDEFGHIK", "targetActivities": [mic("Escherichia coli ATCC 25922", ">64", "µM"),
                                                             mic("Escherichia coli", "2", "µM", "MBC")]},
    {"id": 2, "sequence": "KKKKLLLL", "targetActivities": [mic("Escherichia coli", ">32", "µg/ml")]},
    {"id": 3, "sequence": "AAAAKKKK", "targetActivities": [mic("Escherichia coli", "8", "µM")]},
    {"id": 4, "sequence": "GGGGRRRR", "targetActivities": [mic("Staphylococcus aureus", ">16", "µM")]},
    {"id": 5, "sequence": "GGGGRRRR", "targetActivities": [mic("Staphylococcus aureus", "8", "µM")]},
    {"id": 6, "sequence": "VVVVWWWW", "targetActivities": [mic("Candida albicans", ">128", "µM")]},
    {"id": 7, "sequence": "YYYYTTTT", "targetActivities": [mic("Escherichia coli", ">16", "µM"), mic("Pseudomonas sp.", ">8", "µM")]},
]
DATASET_ROWS = [("ACDEFGHIK", "E. coli", 64.0), ("KKKKLLLL", "Escherichia coli", 32 * 1000 / KKKK_MW),
                ("AAAAKKKK", "E. coli", 8.0), ("GGGGRRRR", "Staphylococcus aureus", 16.0),
                ("VVVVWWWW", "Candida albicans", 100.0), ("YYYYTTTT", "E. coli", 17.0)]


def write_snapshot(d: Path, gz=False):
    text = "\n".join(json.dumps(r, ensure_ascii=False) for r in SNAPSHOT) + "\n"
    p = d / ("snap.jsonl.gz" if gz else "snap.jsonl")
    if gz:
        with gzip.open(p, "wt", encoding="utf-8") as fh:
            fh.write(text)
    else:
        p.write_text(text, encoding="utf-8")
    return p


def write_table(d: Path):
    p = d / "data.csv"
    p.write_text("sequence,species,value\n" + "\n".join(f"{s},{sp},{v!r}" for s, sp, v in DATASET_ROWS) + "\n", encoding="utf-8")
    lay = d / "layout.toml"
    lay.write_text('name = "synthetic"\nscope = "test"\n[input]\nformat = "table"\n[fields]\nsequence = "sequence"\n'
                   'species = "species"\n[value]\nfield = "value"\nunit = "uM"\n', encoding="utf-8")
    return p, lay


class Chemistry(unittest.TestCase):
    def test_parse_concentration(self):
        P = chem.parse_concentration
        self.assertEqual(P(">64"), ("bound_gt", [64.0]))
        self.assertEqual(P(" > 64 "), ("bound_gt", [64.0]))
        self.assertEqual(P(">=32"), ("bound_gt", [32.0]))
        self.assertEqual(P("<2"), ("bound_lt", [2.0]))
        self.assertEqual(P("16-128"), ("range", [16.0, 128.0]))
        self.assertEqual(P("8"), ("value", [8.0]))
        self.assertEqual(P("NA"), (None, []))

    def test_mass_and_units(self):
        self.assertAlmostEqual(chem.peptide_mw("A"), 71.0788 + 18.015)
        self.assertIsNone(chem.peptide_mw("AXA"))
        self.assertIsNone(chem.peptide_mw(""))
        self.assertEqual(chem.normalise_unit("μg/ml"), "ug/ml")
        self.assertIsNone(chem.normalise_unit("%"))
        self.assertAlmostEqual(chem.to_um(32, "ug/ml", "KKKKLLLL"), 32000 / KKKK_MW)
        self.assertAlmostEqual(chem.to_um(500, "nM", "A"), 0.5)
        self.assertIsNone(chem.to_um(1, "ug/ml", "AXA"))


class Species(unittest.TestCase):
    def test_canonical(self):
        c = Canonicaliser(known={"escherichia coli", "escherichia fergusonii"}, aliases={"s. aureus mrsa": "staphylococcus aureus"})
        self.assertEqual(c("Escherichia coli ATCC 25922"), "escherichia coli")
        self.assertEqual(c("E. coli"), "escherichia coli")
        self.assertEqual(c("E.coli"), "escherichia coli")
        self.assertEqual(c("Candida kruseiATCC14243"), "candida krusei")
        self.assertEqual(c("Pseudomonas putidaATCC 17426"), "pseudomonas putida")
        self.assertIsNone(c("Pseudomonas sp."))
        self.assertIsNone(c("Staphylococcus"))
        self.assertIsNone(c(""))
        self.assertEqual(c("S. aureus MRSA"), "staphylococcus aureus")


class Layouts(unittest.TestCase):
    def test_packaged_layouts_validate(self):
        names = [n for n in list_layouts() if n != "dbaasp_jsonl"]
        self.assertGreaterEqual(len(names), 6)
        for n in names:
            check_dataset_layout(load_layout(n))

    def test_bad_layout(self):
        with self.assertRaises(LayoutError):
            check_dataset_layout({"input": {"format": "table"}, "fields": {"sequence": "s"}, "value": {"field": "v", "unit": "uM"}})
        with self.assertRaises(LayoutError):
            load_layout("no_such_layout")


class EndToEnd(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)
        self.snap = write_snapshot(self.d)
        self.data, self.lay = write_table(self.d)

    def tearDown(self):
        self.tmp.cleanup()

    def run_it(self, **kw):
        return cli.run(self.data, self.snap, str(self.lay), draws=200, **kw)

    def test_counts_and_windows(self):
        r = self.run_it()
        self.assertEqual(r["n_pure_bound_pairs_tested"], 4)       # ACDEFGHIK, KKKKLLLL, VVVVWWWW, YYYYTTTT
        self.assertEqual(r["population"]["dataset_pair_is_values_only_in_the_snapshot"], 1)
        self.assertEqual(r["population"]["dataset_pair_is_coexisting_in_the_snapshot"], 1)
        m = {k: v["matches"] for k, v in r["windows"].items()}
        self.assertEqual(m, {"0.001": 2, "0.01": 2, "0.05": 2, "0.11": 3})   # 17 vs >16 is +6.25%
        for w in r["windows"].values():
            self.assertTrue(0.0 <= w["null_rate_mean"] <= w["null_rate_p97.5"] <= w["null_rate_max"] <= 1.0)

    def test_mic_only_and_species_rank(self):
        r = self.run_it()
        self.assertEqual(r["snapshot_stats"]["activities_not_at_species_rank"], 1)    # 'Pseudomonas sp.'

    def test_unit_conversion_flag(self):
        r = self.run_it()
        f = r["unit_conversion_flag"]
        self.assertEqual((f["matched_pairs"], f["converted"], f["not_converted"], f["partly"]), (2, 1, 1, 0))
        rows = {x["sequence"]: x for x in r["_flagged_rows"]}
        self.assertEqual(rows["KKKKLLLL"]["status"], "converted")
        self.assertEqual(rows["KKKKLLLL"]["bound_unit_class"], "mass")
        self.assertEqual(rows["ACDEFGHIK"]["status"], "not_converted")

    def test_matrix_and_per_draw_agree(self):
        snap = cli.load_snapshot(self.snap, cli.check_snapshot_layout(load_layout("dbaasp_jsonl")))
        dcfg = check_dataset_layout(load_layout(str(self.lay)))
        stored, _ = cli.read_dataset(self.data, dcfg, snap.canonicaliser(), snap.id_to_seq)
        items, _ = build_items(stored, snap.pairs)
        a, ma = evaluate(items, [0.01, 0.05], draws=300, seed=7, max_matrix_pairs=100)
        b, mb = evaluate(items, [0.01, 0.05], draws=300, seed=7, max_matrix_pairs=1)
        self.assertEqual((ma, mb), ("matrix", "per-draw"))
        self.assertEqual(a, b)

    def test_gz_snapshot_and_cli(self):
        gz = write_snapshot(self.d, gz=True)
        out, flagged = self.d / "o.json", self.d / "f.csv"
        rc = cli.main([str(self.data), str(gz), "--layout", str(self.lay), "--draws", "100",
                       "--json-out", str(out), "--flagged-out", str(flagged), "--no-hash"])
        self.assertEqual(rc, 0)
        doc = json.loads(out.read_text(encoding="utf-8"))
        self.assertEqual(doc["windows"]["0.05"]["matches"], 2)
        self.assertEqual(len(flagged.read_text(encoding="utf-8").strip().splitlines()), 2)   # header + the one converted pair

    def test_cli_layout_error(self):
        self.assertEqual(cli.main([str(self.data), str(self.snap), "--layout", "nope"]), 2)


class OtherLayouts(unittest.TestCase):
    def test_mapping_records_and_per_row_unit(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            snap = write_snapshot(d)
            raw = d / "raw.data"
            raw.write_text(repr({"ACDEFGHIK": {"bacteria": {("E. coli", "ATCC"): {"value": "64.", "unit": "µM"}}},
                                 "KKKKLLLL": {"bacteria": {("Escherichia coli", ""): {"value": "32", "unit": "µg/ml"}}}}),
                           encoding="utf-8")
            r = cli.run(raw, snap, "grampa_raw_dbaasp_data", draws=50, hash_inputs=False)
            self.assertEqual(r["adapter_stats"]["rows_kept"], 2)
            self.assertEqual(r["windows"]["0.001"]["matches"], 2)
            self.assertEqual(r["unit_conversion_flag"]["not_converted"], 2)   # each value is in its bound's own unit
            rec = d / "corpus.json"
            rec.write_text(json.dumps({"corpus": [["ACDEFGHIK", 1.806179973983887], ["KKKKLLLL", 0.5]]}), encoding="utf-8")
            r = cli.run(rec, snap, "amp_corpus", draws=50, hash_inputs=False)
            self.assertEqual(r["windows"]["0.001"]["matches"], 1)

    def test_directory_glob_and_filter(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            snap = write_snapshot(d)
            (d / "data" / "activity" / "species").mkdir(parents=True)
            (d / "data" / "activity" / "species" / "ecoli.csv").write_text(
                f"sequence,species,activity\nKKKKLLLL,Escherichia coli,32\nACDEFGHIK,E. coli,{64 * chem.peptide_mw('ACDEFGHIK') / 1000!r}\n",
                encoding="utf-8")
            (d / "data" / "activity" / "species" / "ecoli_mic.csv").write_text(
                "sequence,species,activity\nACDEFGHIK,Escherichia coli,1\n", encoding="utf-8")
            r = cli.run(d, snap, "battleamp", draws=50, hash_inputs=False)
            self.assertEqual(r["adapter_stats"]["rows_read"], 2)              # the _mic file is excluded
            f = r["unit_conversion_flag"]
            self.assertEqual((f["not_converted"], f["converted"]), (1, 1))     # ug/ml vs ug/ml bound; ug/ml vs a uM bound
            (d / "g.csv").write_text("sequence,bacterium,value,database\nACDEFGHIK,E. coli,1.8061799,DBAASP\n"
                                     "KKKKLLLL,E. coli,0,APD\n", encoding="utf-8")
            r = cli.run(d / "g.csv", snap, "grampa_csv", draws=50, hash_inputs=False)
            self.assertEqual(r["adapter_stats"]["rows_excluded_by_filter"], 1)


class IdAndScope(unittest.TestCase):
    def test_sequence_from_id_species_scope_and_aliases(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            snap = write_snapshot(d)
            (d / "ids.csv").write_text("ID,MIC,organism\n1,64,E. coli\n2,%r,E. coli\n6,100,C. albicans\n7,17,Escherichia coli\n"
                                       % (32000 / KKKK_MW), encoding="utf-8")
            lay = d / "ids.toml"
            lay.write_text('name = "by id"\n[input]\nformat = "table"\n[fields]\nsequence_from_id = "ID"\nspecies = "organism"\n'
                           'species_scope = ["escherichia coli"]\n[value]\nfield = "MIC"\nunit = "uM"\n', encoding="utf-8")
            r = cli.run(d / "ids.csv", snap, str(lay), draws=50, hash_inputs=False)
            self.assertEqual(r["adapter_stats"]["rows_outside_the_species_scope"], 1)    # C. albicans
            self.assertEqual(r["n_pure_bound_pairs_tested"], 3)                          # ids 1, 2, 7
            self.assertEqual(r["windows"]["0.05"]["matches"], 2)
            lay2 = d / "alias.toml"
            lay2.write_text('name = "alias"\n[species_aliases]\n"coli k12" = "escherichia coli"\n[input]\nformat = "table"\n'
                            '[fields]\nsequence = "sequence"\nspecies = "species"\n[value]\nfield = "v"\nunit = "uM"\n', encoding="utf-8")
            (d / "a.csv").write_text("sequence,species,v\nACDEFGHIK,coli K12,64\nKKKKLLLL,coli K12,1\n", encoding="utf-8")
            r = cli.run(d / "a.csv", snap, str(lay2), draws=50, hash_inputs=False)
            self.assertEqual(r["windows"]["0.05"]["matches"], 1)


REAL = {k: os.environ.get(f"BOUNDCHECK_{k.upper()}") for k in
        ("snapshot", "ampbench", "ecsa", "raw_data", "grampa", "corpus", "battleamp", "reference")}
SKIP = "set BOUNDCHECK_SNAPSHOT/AMPBENCH/ECSA/RAW_DATA/GRAMPA/CORPUS/BATTLEAMP/REFERENCE (tests/README.md)"


@unittest.skipUnless(all(REAL.values()), SKIP)
class SixInputs(unittest.TestCase):
    """Run the checker on the six benchmark inputs and compare with the AMP-Discord uniform_bound_match artefact,
    which used the audit's curated organism map. The bands below are what was measured; see boundcheck/README.md."""

    @classmethod
    def setUpClass(cls):
        cls.ref = {s["source"]: s for s in json.loads(Path(REAL["reference"]).read_text(encoding="utf-8"))["sources"]}
        cls.cache = {}

    def check(self, layout, key, path, n_band=0.06, rate_band=0.02, null_band=0.02):
        r = cli.run(path, REAL["snapshot"], layout, draws=500, hash_inputs=False)
        ref = self.ref[key]["windows"]["0.05"]
        got = r["windows"]["0.05"]
        self.assertLessEqual(abs(got["n"] / ref["n"] - 1), n_band, (got["n"], ref["n"]))
        self.assertLessEqual(abs(got["rate"] - ref["rate"]), rate_band, (got["rate"], ref["rate"]))
        self.assertLessEqual(abs(got["null_rate_mean"] - ref["null_rate_mean"]), null_band)
        return r

    def test_ampbench(self):
        self.check("ampbench_mt", "AMPBench-MT", REAL["ampbench"])

    def test_ecsa(self):
        self.check("ecsa", "EC-SA collection, EC.csv", REAL["ecsa"])

    def test_raw_data(self):
        self.check("grampa_raw_dbaasp_data", "GRAMPA raw DBAASP.data (Witten, QMAP's vendored copy)", REAL["raw_data"])

    def test_grampa(self):
        self.check("grampa_csv", "GRAMPA grampa.csv, the released table", REAL["grampa"])

    def test_corpus(self):
        self.check("amp_corpus", "Antimicrobial-Peptides training corpus, all rows", REAL["corpus"])

    def test_battleamp(self):
        r = self.check("battleamp", "BATTLE-AMP species tables", REAL["battleamp"])
        self.assertGreater(r["unit_conversion_flag"]["not_converted"], 0)


if __name__ == "__main__":
    unittest.main()
