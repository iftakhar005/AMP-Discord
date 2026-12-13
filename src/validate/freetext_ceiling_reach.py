"""Free-text ceilings: how many sit on pairs the benchmarks hold, and what do they do with them?

Two populations whose relation or dose lives only in free text:

  DBAASP note ceilings   rows with concentration `NA` whose note says "Not active up to
                         500 µg/ml" (laundering_check counts 5,939 such rows). The typer
                         reads the note only to decide *negativity*, never the dose.
  DRAMP relation-less    Target_Organism parentheticals with a dose unit but no `=`, `>`
                         or `<` (1,639; 254 with a measure word; 145 readable as measure,
                         value, unit). dramp_evidence._MEAS needs a relation sign.

For each, over (UPPER sequence, canonical species) pairs, and for each of the five
benchmark artefacts (AMPBench-MT table, EC-SA EC/SA csv, GRAMPA csv, Witten & Witten
`*.data`, QMAP dbaasp.json):

  present   the pair has a row / label in the artefact
  equal     a stored value is within 5% of a dose named in the free text (µM, our
            average-mass molecular weight for µg/ml), against a null that shuffles the
            stored values among the present pairs. A hit means a number was read out of
            the free text; a present pair with no hit means the number came from
            elsewhere; an absent pair means the record was dropped.

QMAP's construction code is searched for any read of the note field.

    .venv\\Scripts\\python.exe -m src.validate.freetext_ceiling_reach <ampbench.csv> <ecsa_dir> \\
        <grampa.csv> <witten_data_dir> <qmap_repo_dir>
"""

from __future__ import annotations

import ast
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

OUT = resolve_path("tables") / "ref3_orgmap"
TOL = 0.05
SEED = 20261216
DRAWS = 2000


def dose_um(value, unit, seq):
    """A dose from free text -> µM, or None."""
    from .qmap_label_audit import to_um
    if unit == "mg/ml":
        value, unit = value * 1000.0, "µg/ml"
    return to_um(value, unit, seq)


def near(a, b):
    return b is not None and a is not None and b > 0 and abs(a / b - 1) <= TOL


def hits_and_null(items, rng):
    """items: [(stored µM list, dose µM list)] -> (n, hits, null mean, null p97.5)."""
    n = len(items)
    if not n:
        return {"n": 0}
    hit = sum(any(near(s, d) for s in sv for d in dv) for sv, dv in items)
    stored = [it[0] for it in items]
    null = []
    for _ in range(DRAWS):
        perm = rng.permutation(n)
        null.append(sum(any(near(s, d) for s in stored[perm[i]] for d in items[i][1]) for i in range(n)))
    return {"n": n, "equal_to_a_dose_in_the_free_text": hit,
            "null_mean": float(np.mean(null)), "null_p97_5": float(np.percentile(null, 97.5)),
            "null_max": int(max(null))}


# ---------------------------------------------------------------------------
# benchmark loaders: -> {(UPPER sequence, species): [stored µM]} plus an origin tag per key
# ---------------------------------------------------------------------------

def load_ampbench(path, normalise):
    allk, dbk, drk = defaultdict(list), set(), set()
    for r in csv.DictReader(open(path, encoding="utf-8")):
        o = normalise(r["species"])
        if o.rank != "species":
            continue
        k = (r["sequence"].upper(), o.canonical)
        try:
            allk[k].append(10 ** (6 - float(r["pmic_median"])))
        except ValueError:
            allk[k]
        if "DBAASP" in r["source_databases_public"]:
            dbk.add(k)
        if "DRAMP" in r["source_databases_public"]:
            drk.add(k)
    return allk, {"DBAASP": dbk, "DRAMP": drk}


def ampbench_detail(path, normalise, keys):
    out = []
    for r in csv.DictReader(open(path, encoding="utf-8")):
        o = normalise(r["species"])
        k = (r["sequence"].upper(), o.canonical) if o.rank == "species" else None
        if k in keys:
            out.append((k, r["source_databases_public"], int(r["n_sources"]), int(r["n_exact_records"]),
                        10 ** (6 - float(r["pmic_median"]))))
    return out


def load_ecsa(d):
    out = defaultdict(list)
    for fn, sp, col in (("EC.csv", "escherichia coli", "EC_MIC"), ("SA.csv", "staphylococcus aureus", "SA_MIC")):
        for r in csv.DictReader(open(Path(d) / fn, encoding="utf-8")):
            try:
                out[(r["SEQUENCE"].upper(), sp)].append(float(r[col]))
            except (KeyError, ValueError):
                pass
    return out, {"DBAASP": set(out)}


def load_grampa(path, species_of):
    out, byorigin = defaultdict(list), defaultdict(set)
    for r in csv.DictReader(open(path, encoding="utf-8")):
        sp = species_of(r["bacterium"])
        if not sp:
            continue
        k = (r["sequence"].upper(), sp)
        try:
            out[k].append(10 ** float(r["value"]))
        except ValueError:
            out[k]
        byorigin[r["database"]].add(k)
    return out, dict(byorigin)


def load_witten(d, species_of):
    from .witten_bound_check import unit_key
    out, byorigin, skipped = defaultdict(list), {}, Counter()
    for name in ("DBAASP", "DRAMP"):
        keys = set()
        data = ast.literal_eval((Path(d) / f"{name}.data").read_text(encoding="utf-8"))   # literals only
        for seq, e in data.items():
            for (bact, _strain), v in (e.get("bacteria") or {}).items():
                sp = species_of(bact)
                if not sp:
                    skipped[f"{name}_species_unresolved"] += 1
                    continue
                k = (str(seq).upper(), sp)
                keys.add(k)
                try:
                    val = float(str(v["value"]).strip().rstrip("."))
                except ValueError:
                    continue
                uk = unit_key(v.get("unit")) or str(v.get("unit"))
                um = dose_um(val, {"uM": "µM", "ug": "µg/ml"}.get(uk), str(seq).upper())
                if um:
                    out[k].append(um)
        byorigin[name] = keys
    for k in set().union(*byorigin.values()):
        out[k]
    return out, byorigin, dict(skipped)


def load_qmap(repo_json, normalise):
    out = defaultdict(list)
    for e in json.loads(Path(repo_json).read_text(encoding="utf-8")):
        for name, vals in (e.get("targets") or {}).items():
            o = normalise(" ".join(name.split()[:2]))
            if o.rank != "species":
                continue
            out[(str(e["sequence"]).upper(), o.canonical)].extend(float(v) for v in vals if v is not None)
    return out, {"DBAASP": set(out)}


def qmap_note_reads(qdir):
    """Lines in QMAP's DBAASP construction code that touch a `note` field, and the NA branch."""
    n_note, na = [], []
    for p in sorted(Path(qdir, "data", "dbaasp").rglob("*.py")):
        for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
            if re.search(r"\bnote\b", line, re.I):
                n_note.append(f"{p.name}:{i}: {line.strip()[:100]}")
            if "'NA'" in line or '"NA"' in line:
                na.append(f"{p.name}:{i}: {line.strip()[:100]}")
    return n_note, na


# ---------------------------------------------------------------------------
# the two populations
# ---------------------------------------------------------------------------

def note_population(tc, normalise):
    from .laundering_check import dbaasp_index
    from .silent_resolution import parse_conc
    idx, scan = dbaasp_index(tc, normalise)
    fun = Counter()
    pairs = defaultdict(lambda: {"doses": [], "numeric": 0, "numeric_um": [], "rows": 0})
    for (seq, org), toks in idx.items():
        for t in toks:
            if not t.own_seq:
                continue
            if t.via == "note":
                fun["note_ceiling_rows_all"] += 1
                if seq == "":
                    fun["on_an_empty_sequence_key"] += 1
                    continue
                fun[f"axis={t.axis}"] += 1
                fun[f"measure={t.measure}"] += 1
                if t.axis != "antibacterial":
                    continue
                um = dose_um(t.value, t.unit, seq.upper())
                p = pairs[(seq.upper(), org)]
                p["rows"] += 1
                if um:
                    p["doses"].append(um)
                else:
                    fun["antibacterial_dose_not_convertible"] += 1
            elif t.axis == "antibacterial":
                kind, vals = parse_conc(t.raw)
                if kind:
                    p = pairs[(seq.upper(), org)]
                    p["numeric"] += 1
                    um = dose_um(vals[0], t.unit, seq.upper())
                    if um:
                        p["numeric_um"].append(um)
    notes = {k: v for k, v in pairs.items() if v["doses"]}
    for v in notes.values():
        # the part of the note dose that no numeric row of the pair already states
        v["exclusive"] = [d for d in v["doses"] if not any(near(d, n) for n in v["numeric_um"])]
    fun["gt_in_note_only_counter"] = scan["gt_in_note_only"]
    fun["antibacterial_note_pairs"] = len(notes)
    fun["of_which_no_numeric_concentration_row_in_the_pair"] = sum(1 for v in notes.values() if not v["numeric"])
    all_notes = {k: v for k, v in pairs.items() if v["rows"]}
    return notes, dict(fun), all_notes


def dramp_relationless(normalise):
    from ..conflict import dramp_evidence as de
    from .hard_case_sheet import load_primary
    from .laundering_check import BARE, DOSE, MEASURE_WORD, _NOTE_VAL
    rows, cnt = [], Counter()
    for rec in load_primary():
        text = de._REF.sub(" ", de.normalise(str(rec["target_organism_raw"] or "")))
        for section in de._SECTION_SPLIT.split(text):
            section = section.strip().strip(".;")
            if not section:
                continue
            hm = de._HEADER.match(section)
            header, body = (hm.group(1).strip(), hm.group(2)) if hm else ("", section)
            for em in de._ENTRY.finditer(body):
                org = em.group(1).strip(" .;:")
                if not org:
                    continue
                ptxt = de.strip_error_bars(de.normalise(em.group(2)))
                if list(de._MEAS.finditer(ptxt)) or list(de._NOT_ACTIVE.finditer(ptxt)):
                    continue
                if not DOSE.search(em.group(2)):
                    continue
                cnt["parentheticals_with_a_dose_unit_and_no_parsed_measurement"] += 1
                mw_ = bool(MEASURE_WORD.search(em.group(2)))
                cnt["with_a_measure_word"] += mw_
                bm = BARE.search(ptxt)
                cnt["readable_as_measure_value_unit"] += bool(bm)
                o = normalise(org)
                kingdom, _ = de._kingdom(header, org)
                cnt[f"kingdom={kingdom}"] += 1
                cnt[f"rank={o.rank}"] += 1
                cnt[f"kingdom={kingdom}|rank={o.rank}"] += 1
                doses = []
                for m in _NOTE_VAL.finditer(em.group(2)):
                    u = re.sub(r"\s+", "", m.group(2)).lower().replace("μ", "µ")
                    unit = ("µM" if u in {"µm", "um", "microm"} else
                            "µg/ml" if re.match(r"^(µg|ug|microg)/mi?l+$", u) else
                            "mg/ml" if u == "mg/ml" else "nM" if u in {"nm", "nanom"} else "mM" if u == "mm" else None)
                    um = dose_um(float(m.group(1)), unit, str(rec["sequence"]).upper()) if unit else None
                    if um:
                        doses.append(um)
                if o.rank == "species":
                    cnt["on_a_species_rank_organism"] += 1
                    rows.append({"id": rec["dramp_id"], "key": (str(rec["sequence"]).upper(), o.canonical),
                                 "measure_word": mw_, "readable": bool(bm), "doses": doses})
                    cnt["with_a_convertible_dose"] += bool(doses)
    return rows, dict(cnt)


def main() -> None:
    from .recompute_orgmap import patch
    patch()
    require_fixed_map(__name__)
    from ..conflict import typed_conflicts as tc
    from ..conflict.organism import normalise
    from .witten_bound_check import v4_context
    from . import type_a_partition as tap
    tap.configure(**dict(tap.CONFIGS)["C6_species_match"])     # as laundering_check runs it

    ab_csv, ecsa_dir, grampa_csv, witten_dir, qmap_dir = sys.argv[1:6]
    _, species_of = v4_context()
    rng = np.random.default_rng(SEED)

    notes, note_funnel, all_notes = note_population(tc, normalise)
    assert note_funnel["gt_in_note_only_counter"] == 5939, note_funnel["gt_in_note_only_counter"]
    dr_rows, dr_funnel = dramp_relationless(normalise)

    bench = {}
    bench["AMPBench-MT"] = load_ampbench(ab_csv, normalise)
    bench["EC-SA"] = load_ecsa(ecsa_dir)
    bench["GRAMPA"] = load_grampa(grampa_csv, species_of)
    w, worig, wskip = load_witten(witten_dir, species_of)
    bench["Witten-Witten"] = (w, worig)
    bench["QMAP"] = load_qmap(Path(resolve_path("raw")) / "qmap" / "dbaasp.json", normalise)
    n_note, na_lines = qmap_note_reads(qmap_dir)

    out = {"population": "antibacterial-axis DBAASP rows with concentration NA and a not-active note naming a dose; "
                         "DRAMP Target_Organism parentheticals with a dose unit and no parsed relation",
           "join_key": "(UPPER sequence, canonical species)",
           "tolerance": TOL, "witten_skipped": wskip,
           "dbaasp_note_funnel": note_funnel, "dramp_relationless_funnel": dr_funnel,
           "qmap_code_reads_of_a_note_field": n_note, "qmap_code_NA_branch": na_lines,
           "benchmarks": {}}

    for name, (vals, origin) in bench.items():
        b = {"pairs_in_artefact": len(vals), "origins": {o: len(k) for o, k in origin.items()}}
        # --- DBAASP note ceilings
        scope = {k: v for k, v in notes.items() if name != "EC-SA" or k[1] in ("escherichia coli", "staphylococcus aureus")}
        dbo = origin.get("DBAASP", set())
        present = {k: v for k, v in scope.items() if k in vals}
        only = {k: v for k, v in scope.items() if not v["numeric"]}
        items = lambda d, f="doses": [(vals[k], v[f]) for k, v in d.items() if vals[k] and v[f]]
        b["dbaasp_note"] = {
            "note_pairs_in_the_artefact_species_scope": len(scope),
            "present_in_artefact": len(present),
            "present_with_a_stored_value": sum(1 for k in present if vals[k]),
            "present_and_origin_names_dbaasp": sum(1 for k in present if k in dbo),
            "note_only_pairs": len(only),
            "note_only_present_in_artefact": sum(1 for k in only if k in vals),
            "note_only_present_and_origin_names_dbaasp": sum(1 for k in only if k in dbo),
            "value_equals_note_dose_all_present": hits_and_null(items(present), rng),
            "value_equals_a_note_dose_that_no_numeric_row_states": hits_and_null(items(present, "exclusive"), rng),
            "note_only_present_value_equals_note_dose": hits_and_null(
                [(vals[k], v["doses"]) for k, v in only.items() if k in vals and vals[k]], rng),
        }
        # --- DRAMP relation-less doses
        keyed = [r for r in dr_rows]
        pres = [r for r in keyed if r["key"] in vals]
        dpres = {r["key"]: r for r in pres if r["doses"]}
        dp_items = [(vals[r["key"]], r["doses"]) for r in pres if r["doses"] and vals[r["key"]]]
        origin_dr = origin.get("DRAMP", set())
        b["dramp_relationless"] = {
            "entries_on_species_rank_organisms": len(keyed),
            "distinct_pairs": len({r["key"] for r in keyed}),
            "entries_whose_pair_is_present": len(pres),
            "distinct_pairs_present": len({r["key"] for r in pres}),
            "entries_present_and_origin_names_dramp": sum(1 for r in pres if r["key"] in origin_dr),
            "readable_entries_present": sum(1 for r in pres if r["readable"]),
            "value_equals_a_dose_in_the_parenthetical": hits_and_null(dp_items, rng),
            "origin_tagged_dramp_only": hits_and_null(
                [(vals[r["key"]], r["doses"]) for r in pres if r["doses"] and vals[r["key"]] and r["key"] in origin_dr], rng)
            if origin_dr else None,
        }
        if name == "AMPBench-MT":
            keys = {k for k in only if k in vals}
            det = ampbench_detail(ab_csv, normalise, keys)
            hit_rows = [(k, src, ns, ne, um) for k, src, ns, ne, um in det
                        if any(near(um, d) for d in notes[k]["doses"])]
            b["note_only_pairs_present_detail"] = {
                "rows": len(det), "sources_named": dict(Counter(src for _, src, *_ in det)),
                "rows_equal_to_the_note_dose": [
                    {"sequence": k[0], "species": k[1], "sources": src, "n_sources": ns, "n_exact_records": ne,
                     "um": round(um, 3), "note_doses_um": [round(d, 3) for d in notes[k]["doses"]]}
                    for k, src, ns, ne, um in hit_rows],
                "of_which_sources_named": dict(Counter(src for _, src, *_ in hit_rows))}
        out["benchmarks"][name] = b
        print(name, json.dumps(b, ensure_ascii=False, default=str)[:900])

    # ---- the count that matters for the write-up: antibacterial censored results whose ceiling
    # exists only in a free-text note, and how many of them reach any benchmark
    only = {k: v for k, v in all_notes.items() if not v["numeric"]}
    in_any = {k for k in only if any(k in vals for vals, _ in bench.values())}
    in_dbaasp_origin = {k for k in only if any(k in origin.get("DBAASP", ()) for _, origin in bench.values())}
    out["reach_summary"] = {
        "population": "DBAASP antibacterial-axis rows with concentration NA and a not-active note naming a dose "
                      "(multimer rows excluded); a pair is note-only when no concentration-held row of any "
                      "measure exists for it in DBAASP",
        "note_ceiling_rows_antibacterial": sum(v["rows"] for v in all_notes.values()),
        "pairs": len(all_notes),
        "note_only_pairs": len(only),
        "note_only_rows": sum(v["rows"] for v in only.values()),
        "note_only_pairs_present_in_any_of_the_five_artefacts_any_origin": len(in_any),
        "note_only_pairs_present_with_DBAASP_as_the_origin": len(in_dbaasp_origin),
        "note_only_pairs_reaching_no_artefact": len(only) - len(in_any),
        "note_only_rows_on_pairs_reaching_no_artefact": sum(v["rows"] for k, v in only.items() if k not in in_any),
        "note_only_rows_on_pairs_present_via_another_database_only": sum(
            v["rows"] for k, v in only.items() if k in in_any and k not in in_dbaasp_origin),
        "dbaasp_origin_pairs_detail": [
            {"sequence": k[0], "species": k[1], "artefacts": [n for n, (_, o) in bench.items() if k in o.get("DBAASP", ())],
             "stored_um": {n: [round(x, 3) for x in bench[n][0][k]] for n, (_, o) in bench.items() if k in o.get("DBAASP", ())},
             "note_rows": only[k]["rows"], "note_doses_um": [round(x, 3) for x in only[k]["doses"]]}
            for k in sorted(in_dbaasp_origin)],
        "pairs_with_numeric_rows_too": len(all_notes) - len(only),
        "rows_on_pairs_with_numeric_rows_too": sum(v["rows"] for k, v in all_notes.items() if v["numeric"]),
    }
    print("reach_summary", json.dumps(out["reach_summary"]))
    with atomic_open(OUT / "freetext_ceiling_reach.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False, default=str)
    print("funnel", note_funnel, dr_funnel, "qmap note reads", n_note, "NA", na_lines)
    print("-> freetext_ceiling_reach.json")


if __name__ == "__main__":
    main()
