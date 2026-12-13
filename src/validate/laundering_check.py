"""Are Type A conflicts manufactured by a bound stored as a value?

The hypothesis. A source that stores ">128" as 128 presents a non-measurement as a
measurement. If that laundered value then meets a genuine measurement elsewhere, the
resulting cross-database (Type A) conflict is made by the substitution, not by any
disagreement between laboratories.

Step 1  Do DRAMP and dbAMP preserve the censoring relation?
        1a  where is the relation carried (field / free-text string / not at all)
        1b  for (sequence, species) pairs where DBAASP holds ONLY ">X" MIC rows (the
            15,845 pure-bound pairs of inter_study_disagreement), what share of the
            DRAMP / dbAMP MIC records on the same pair carry X as an apparent
            measurement (no ">")? Permutation null: the records' (value, unit) are
            shuffled among the records, within unit.
Step 2  Of the Type A (category a) cells of the ref-3 configuration (393), how many have
        a censored bound on at least one side, and on which side?
Step 3  How many have, on the POSITIVE side, a numeric value equal (same number, same
        unit) to a censored bound held for the same (sequence, species) pair by any
        source? Split: equal to the cell's own negative-side bound / to another bound.

Cells are rebuilt exactly as type_a_partition builds its C6_species_match configuration
and the count is asserted to equal that artefact's 393 before anything is measured.

    .venv\\Scripts\\python.exe -m src.validate.laundering_check
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
import zipfile
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
SEED = 20261213
DRAWS = 2000

Tok = namedtuple("Tok", "db rid measure rel value unit state axis org raw mkey own_seq via pmids strain")
REL_SYMBOL = re.compile(r"[<>≤≥＜＞]\s*=?\s*\d")
_NUM = re.compile(r"\d+(?:\.\d+)?")
DOSE = re.compile(r"\d\s*(?:\u00b5|\u03bc|u|n|m)?\s*(?:M\b|mol|g\s*/\s*m[lL])")
MEASURE_WORD = re.compile(r"\b(?:MIC|MBC|MFC|MLC|MEC|IC|EC|LC|LD|ED|GI)\d{0,2}\b", re.I)
BARE = re.compile(r"\b((?:MIC|MBC|MFC|MLC|MEC|IC|EC|LC|LD|ED|GI)\d{0,2})\s*:?\s*(\d+(?:\.\d+)?)\s*"
                  r"(\u00b5g/ml|\u03bcg/ml|ug/ml|mg/ml|\u00b5M|\u03bcM|uM|microM|nM|mM)(?![A-Za-z])", re.I)


def canon_unit(u):
    if not u:
        return None
    u = str(u).replace("μ", "µ")
    return ("µg/ml" if u.lower() in {"ug/ml", "µg/ml"}
            else "µM" if u.lower() in {"um", "µm"} else u)


def parse_rel(text):
    """-> (rel, value) with rel in gt | lt | eq | range, or (None, None) if no number.
    gt covers '>' and '>='; lt covers '<' and '<='; eq is an exact value (bare or '=')."""
    from ..conflict.bounds import clean
    c = clean(text).replace(" ", "")
    while c.startswith("="):
        c = c[1:]
    m = _NUM.search(c)
    if not m:
        return None, None
    v = float(m.group(0))
    if c.startswith(">"):
        return "gt", v
    if c.startswith("<"):
        return "lt", v
    if re.match(r"^\d+(?:\.\d+)?-\d", c):
        return "range", v
    return "eq", v


_NOTE_NEG = re.compile(r"not\s+active|no\s+(?:activity|inhibition)|inactive", re.I)
_NOTE_VAL = re.compile(
    r"(\d+(?:\.\d+)?)\s*(\u00b5\s*M|\u03bc\s*M|u\s*M|micro\s*M|\u00b5\s*g\s*/\s*ml|\u03bc\s*g\s*/\s*ml|"
    r"ug\s*/\s*ml|micro\s*g\s*/\s*mi?l+|mg\s*/\s*ml|nM|nano\s*M|mM)(?![A-Za-z])", re.I)


def note_ceiling(note):
    """'Not active up to 500 \u00b5g/ml' -> (500.0, '\u00b5g/ml'): the highest dose named in a
    not-active note. None when the note names no dose in a recognised unit."""
    if not note or not _NOTE_NEG.search(str(note)):
        return None
    found = []
    for m in _NOTE_VAL.finditer(str(note)):
        u = re.sub(r"\s+", "", m.group(2)).lower().replace("\u03bc", "\u00b5")
        unit = ("\u00b5M" if u in {"\u00b5m", "um", "microm"} else
                "\u00b5g/ml" if re.match(r"^(\u00b5g|ug|microg)/mi?l+$", u) else
                "mg/ml" if u == "mg/ml" else "nM" if u in {"nm", "nanom"} else "mM" if u == "mm" else None)
        if unit:
            found.append((float(m.group(1)), unit))
    return max(found) if found else None


_STRAIN_BITS = re.compile(r"\d[\d\-./]*[A-Za-z]*|[A-Za-z]+\d[\w\-./]*")


def strain_of(name):
    """The digit-bearing designations in an organism string ('ATCC 25923' -> {'25923'}):
    enough to tell strain 99-1 from strain 97-4, and nothing finer."""
    return frozenset(m.group(0).lower().lstrip("0") or "0" for m in _STRAIN_BITS.finditer(str(name or ""))
                     if not re.fullmatch(r"\d{1,2}", m.group(0)) or "-" in m.group(0))


def strain_rel(p, b):
    if not p.strain or not b.strain:
        return "unknown"
    return "same" if p.strain & b.strain else "different"


def same_value(a, b):
    return (a.value is not None and b.value is not None and a.unit == b.unit
            and math.isclose(a.value, b.value, rel_tol=1e-6, abs_tol=1e-9))


def same_number(a, b):
    return (a.value is not None and b.value is not None
            and math.isclose(a.value, b.value, rel_tol=1e-6, abs_tol=1e-9))


# ---------------------------------------------------------------------------
# Token tables, one per source, keyed (sequence, canonical species)
# ---------------------------------------------------------------------------

def dbaasp_index(tc, normalise):
    idx = defaultdict(list)
    scan = Counter()
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            own = str(rec.get("sequence") or "").strip()
            # A record with no top-level sequence is kept under the empty key, as
            # inter_study_disagreement keyed it (its 74,162 / 15,845 anchor counts those
            # phantom pairs; they join to nothing and are reported separately below).
            seqs = [(own, True)]
            for mono in rec.get("monomers") or []:
                if mono.get("sequence") and str(mono["sequence"]).strip():
                    seqs.append((str(mono["sequence"]).strip(), False))
            acc = rec.get("dbaaspId") or rec.get("id")
            art_pmids = []
            for art in rec.get("articles") or []:
                pm = (art.get("pubmed") or {}).get("pubmedId")
                art_pmids.append(str(pm).strip() if pm else None)
            all_pmids = frozenset(x for x in art_pmids if x)
            for a in rec.get("targetActivities") or []:
                try:
                    ix_ = int(str(a.get("reference")).strip()) - 1
                    one = art_pmids[ix_] if 0 <= ix_ < len(art_pmids) else None
                except (TypeError, ValueError):
                    one = None
                pmids = frozenset({one}) if one else all_pmids
                species = (a.get("targetSpecies") or {}).get("name")
                axis = tc.target_axis(species)
                if axis in {"mammalian", "unknown"}:
                    continue
                org = normalise(species)
                if org.rank != "species":
                    continue
                measure = (a.get("activityMeasureGroup") or {}).get("name")
                raw_unit = (a.get("unit") or {}).get("name")
                conc = a.get("concentration")
                rel, val = parse_rel(conc)
                scan[rel or "none"] += 1
                eligible = True
                if axis == "antibacterial" and measure not in tc.BACTERIAL_MEASURES:
                    eligible = bool(measure is None
                                    and tc.activity_state(conc, a.get("note"), raw_unit) == "negative")
                state = tc.activity_state(conc, a.get("note"), raw_unit) if eligible else None
                mkey = tc.measurement_key(measure or "?", conc)
                via, unit_ = "concentration", canon_unit(raw_unit)
                if rel is None:
                    ceil = note_ceiling(a.get("note"))
                    if ceil is not None:
                        rel, val, unit_, via = "gt", ceil[0], ceil[1], "note"
                        scan["gt_in_note_only"] += 1
                for s, is_own in seqs:
                    idx[(s, org.canonical)].append(Tok(
                        "dbaasp", acc, measure, rel, val, unit_, state, axis,
                        org.canonical, str(conc) if via == "concentration" else str(a.get("note")),
                        mkey, is_own, via, pmids, strain_of(species)))
    return idx, scan


def dbamp_index(tc, normalise):
    import openpyxl
    idx = defaultdict(list)
    scan = Counter()
    cols = Counter()
    unparsed = []
    zf = zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip")
    wb = openpyxl.load_workbook(io.BytesIO(zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")), read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    header = list(next(it))
    i_seq, i_tgt, i_id = header.index("Seq"), header.index("Targets"), header.index("dbAMP_ID")
    n_rows = 0
    for row in it:
        n_rows += 1
        for h, v in zip(header, row):
            if v is not None and REL_SYMBOL.search(str(v)):
                cols[h] += 1
        seq = row[i_seq]
        if not seq or not row[i_tgt]:
            continue
        seq = str(seq).strip()
        for seg in str(row[i_tgt]).split("&&"):
            for part in tc.split_dbamp_segment(seg):
                if not part.strip():
                    continue
                axis = tc.target_axis(part)
                if axis in {"mammalian", "unknown"}:
                    continue
                org = normalise(tc.strip_segment_header(part))
                measure, value, unit = tc.parse_dbamp_measurement(part)
                if measure is None:
                    scan["none"] += 1
                    if org.rank == "species":
                        idx[(seq, org.canonical)].append(Tok(
                            "dbamp", row[i_id], None, None, None, None, None, axis, org.canonical,
                            part.strip()[:90], None, True, "targets", frozenset(), strain_of(part.split("(")[0])))
                    if DOSE.search(part):
                        scan["unparsed_with_a_dose"] += 1
                        if MEASURE_WORD.search(part):
                            scan["unparsed_with_a_dose_and_a_measure_word"] += 1
                    if re.search(r"\(\s*[^)]*\d", part) and len(unparsed) < 8:
                        unparsed.append(part.strip()[:110])
                    continue
                rel, val = parse_rel(value)
                if measure == "NOTACTIVE":
                    rel = "gt"
                scan[rel or "none"] += 1
                state = tc.activity_state(value, None, unit)
                if org.rank != "species":
                    continue
                idx[(seq, org.canonical)].append(Tok(
                    "dbamp", row[i_id], measure, rel, val, canon_unit(unit), state, axis,
                    org.canonical, part.strip()[:90], tc.measurement_key(measure, value), True,
                    "targets", frozenset(), strain_of(part.split("(")[0])))
    wb.close()
    return idx, scan, cols, n_rows, unparsed


def dramp_index(normalise, pmid_of):
    """DRAMP Target_Organism entries with the relation kept. Mirrors
    dramp_evidence.parse exactly (checked below against parse())."""
    from ..conflict import dramp_evidence as de
    from .hard_case_sheet import load_primary
    idx = defaultdict(list)
    scan = Counter()
    parity = Counter()
    recs = load_primary()
    for rec in recs:
        text = de.normalise(str(rec["target_organism_raw"] or ""))
        text = de._REF.sub(" ", text)
        mine = []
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
                kingdom, _ = de._kingdom(header, org)
                toks = []
                ptxt = de.strip_error_bars(de.normalise(em.group(2)))
                for m in de._MEAS.finditer(ptxt):
                    q = m.group(2).replace("=", "", 1) if m.group(2).startswith("=") else m.group(2)
                    q = q.strip()
                    rel = "gt" if q.startswith(">") else "lt" if q.startswith("<") else "eq"
                    toks.append((m.group(1).upper(), rel, float(m.group(3)), de._unit(m.group(4))))
                for m in de._NOT_ACTIVE.finditer(ptxt):
                    toks.append(("NOTACTIVE", "gt", float(m.group(1)), de._unit(m.group(2))))
                mine.append((org, kingdom, toks, em.group(2)))
                o = normalise(org)
                for measure, rel, val, unit in toks:
                    scan[rel] += 1
                    if o.rank == "species":
                        idx[(rec["sequence"], o.canonical)].append(Tok(
                            "dramp", rec["dramp_id"], measure, rel, val, canon_unit(unit),
                            None, kingdom, o.canonical, em.group(2)[:90], None, True, "target_organism",
                            frozenset(pmid_of.get(rec["dramp_id"], ())), strain_of(org)))
                if not toks:
                    scan["none"] += 1
                    if re.search(r"\d", em.group(2)):
                        scan["parenthetical_with_digits_unparsed"] += 1
                    if DOSE.search(em.group(2)):
                        scan["unparsed_with_a_dose"] += 1
                        if MEASURE_WORD.search(em.group(2)):
                            scan["unparsed_with_a_dose_and_a_measure_word"] += 1
                    bm = BARE.search(ptxt)
                    if bm:
                        scan["bare_value_no_relation_sign"] += 1
                        if o.rank == "species":
                            idx[(rec["sequence"], o.canonical)].append(Tok(
                                "dramp", rec["dramp_id"], bm.group(1).upper(), "bare", float(bm.group(2)),
                                canon_unit(bm.group(3).replace("micro", "\u00b5")), None, kingdom, o.canonical,
                                em.group(2)[:90], None, True, "target_organism",
                                frozenset(pmid_of.get(rec["dramp_id"], ())), strain_of(org)))
                    if o.rank == "species":
                        idx[(rec["sequence"], o.canonical)].append(Tok(
                            "dramp", rec["dramp_id"], None, None, None, None, None, kingdom,
                            o.canonical, em.group(2)[:90], None, True, "target_organism",
                            frozenset(pmid_of.get(rec["dramp_id"], ())), strain_of(org)))
        ref = [(e.organism, e.kingdom, [(m.measure, m.kind, m.value, m.unit) for m in e.measurements])
               for e in de.parse(rec["target_organism_raw"])]
        got = [(o, k, [(m, "bound" if r == "gt" else "value", v, de._unit(u) if u else None)
                       for m, r, v, u in t]) for o, k, t, _ in mine]
        got = [(o, k, [(m, kd, v, u) for m, kd, v, u in ms]) for o, k, ms in got]
        parity["records"] += 1
        parity["identical_to_dramp_evidence.parse"] += int(
            [(o, k, sorted(ms)) for o, k, ms in ref] == [(o, k, sorted(ms)) for o, k, ms in got])
    return idx, scan, recs, parity


# ---------------------------------------------------------------------------
# Step 1
# ---------------------------------------------------------------------------

def dramp_column_scan():
    import openpyxl
    out = {}
    for stratum in ("general_amps", "clinical_amps", "patent_amps"):
        wb = openpyxl.load_workbook(RAW / "dramp" / f"{stratum}.xlsx", read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        cols, n = Counter(), 0
        for row in it:
            n += 1
            for h, v in zip(header, row):
                if v is not None and REL_SYMBOL.search(str(v)):
                    cols[h] += 1
        wb.close()
        out[stratum] = {"rows": n, "columns": len(header), "cells_with_a_relation_symbol_by_column": dict(cols)}
    return out


def pure_bound_pairs(dbaasp_idx):
    """The 74,162 pairs / 15,845 pure-bound pairs of inter_study_disagreement, rebuilt
    from the token table with that artefact's parse (parse_conc on the raw string)."""
    from .ampbench_bound_scan import pair_class
    from .silent_resolution import parse_conc
    pairs, strains = {}, {}
    for (seq, org), toks in dbaasp_idx.items():
        rows, st = [], []
        for t in toks:
            if not (t.own_seq and t.measure == "MIC" and t.axis == "antibacterial") or t.via == "note":
                continue
            kind, vals = parse_conc(t.raw)
            if kind:
                rows.append((kind, vals[0], t.unit))
                st.append(t.strain)
        if rows:
            pairs[(seq, org)] = rows
            strains[(seq, org)] = st
    pure = {k: [(x, u, strains[k][i]) for i, (kd, x, u) in enumerate(rows) if kd == "bound_gt"]
            for k, rows in pairs.items() if pair_class(rows) == "pure_bound"}
    return pairs, pure


def pure_bound_pairs_ext(dbaasp_idx):
    """The same pairs, but a ceiling written in the note of a concentration-NA row counts
    as a bound too (the anchor population reads the concentration field only)."""
    from .ampbench_bound_scan import pair_class
    from .silent_resolution import parse_conc
    pure = {}
    for (seq, org), toks in dbaasp_idx.items():
        if seq == "":
            continue
        rows = []
        for t in toks:
            if not (t.own_seq and t.axis == "antibacterial"):
                continue
            if t.via == "note":
                if t.measure in (None, "MIC"):
                    rows.append(("bound_gt", t.value, t.unit, t.strain))
                continue
            if t.measure == "MIC":
                kind, vals = parse_conc(t.raw)
                if kind:
                    rows.append((kind, vals[0], t.unit, t.strain))
        if rows and pair_class([r[:3] for r in rows]) == "pure_bound":
            pure[(seq, org)] = [(x, u, st) for kd, x, u, st in rows if kd == "bound_gt"]
    return pure


def perm_null(items, equal_to, rng):
    """items: list of (unit, value, bound_list). Shuffle values among items, within
    unit; return the per-draw count of items whose shuffled value equals one of their
    own bounds."""
    by_unit = defaultdict(list)
    for i, (u, v, _b) in enumerate(items):
        by_unit[u].append(i)
    counts = []
    for _ in range(DRAWS):
        c = 0
        for u, ix in by_unit.items():
            vals = [items[i][1] for i in ix]
            perm = rng.permutation(len(vals))
            for j, i in enumerate(ix):
                v = vals[perm[j]]
                if any(bu == u and math.isclose(v, bx, rel_tol=1e-6, abs_tol=1e-9) for bx, bu in items[i][2]):
                    c += 1
        counts.append(c)
    return counts


def step1b(pure, db_idx, name, rng, measure_filter="MIC"):
    """Records of one database on the pure-bound pairs."""
    toks_by_pair = {k: [t for t in db_idx.get((k[0], k[1]), [])
                        if t.axis == "antibacterial"] for k in pure}
    all_on = [(k, t) for k, ts in toks_by_pair.items() for t in ts]
    mic = [(k, t) for k, t in all_on if t.measure is not None and t.measure.upper().startswith(measure_filter)]
    res = {"pairs_with_any_record": len({k for k, _ in all_on}),
           "pairs_with_a_MIC_value_or_bound": len({k for k, _ in mic}),
           "records_with_any_entry_on_these_pairs": len({t.rid for _, t in all_on}),
           "records_with_a_MIC_token_on_these_pairs": len({t.rid for _, t in mic}),
           "MIC_tokens": len(mic),
           "MIC_tokens_by_relation": dict(Counter(t.rel for _, t in mic))}
    eq = [(k, t) for k, t in mic if t.rel in ("eq", "bare")]
    gt = [(k, t) for k, t in mic if t.rel == "gt"]

    from types import SimpleNamespace as NS

    def hits(pairs_, same):
        out = []
        for k, t in pairs_:
            for bx, bu, bs in pure[k]:
                b = NS(value=bx, unit=bu, strain=bs)
                if same(t, b):
                    out.append((k, t, b))
                    break
        return out
    eq_same_unit = hits(eq, same_value)
    eq_any_unit = hits(eq, lambda t, b: same_number(t, b))
    gt_same_unit = hits(gt, same_value)
    res["exact_value_tokens"] = {
        "n": len(eq), "of_which_with_no_relation_sign_at_all": sum(1 for _, t in eq if t.rel == "bare"),
        "equal_to_the_DBAASP_bound_same_number_same_unit": len(eq_same_unit),
        "equal_to_the_DBAASP_bound_same_number_any_unit": len(eq_any_unit),
        "pairs": len({k for k, _ in eq}), "pairs_with_equal": len({k for k, _, _ in eq_same_unit}),
        "records_with_equal": len({t.rid for _, t, _ in eq_same_unit}),
        "equal_by_strain_relation": dict(Counter(strain_rel(t, b) for _, t, b in eq_same_unit)),
        "share_of_exact_tokens": (len(eq_same_unit) / len(eq)) if eq else None,
        "share_of_all_MIC_tokens_on_these_pairs": (len(eq_same_unit) / len(mic)) if mic else None,
        "share_of_all_tokens_on_these_pairs": (len(eq_same_unit) / len(all_on)) if all_on else None}
    res["bound_carrying_tokens"] = {
        "n": len(gt), "equal_to_the_DBAASP_bound_same_number_same_unit": len(gt_same_unit),
        "share_equal": (len(gt_same_unit) / len(gt)) if gt else None}
    if eq:
        items = [(t.unit, t.value, [(b[0], b[1]) for b in pure[k]]) for k, t in eq]
        counts = perm_null(items, None, rng)
        res["exact_value_tokens"]["permutation_null"] = {
            "mean": float(np.mean(counts)), "p97.5": float(np.percentile(counts, 97.5)),
            "max": int(np.max(counts)), "draws": DRAWS, "seed": SEED, "within": "unit"}
    res["exact_value_tokens"]["rows_equal"] = [
        {"sequence": k[0], "species": k[1], "record": t.rid, "measure": t.measure,
         "value": t.value, "unit": t.unit, "raw": t.raw, "organism_strain_bits": sorted(t.strain),
         "bound_strain_bits": sorted(b.strain), "strain_relation": strain_rel(t, b)}
        for k, t, b in eq_same_unit]
    return res


# ---------------------------------------------------------------------------
# Steps 2 and 3
# ---------------------------------------------------------------------------

def main() -> None:
    from .recompute_orgmap import patch
    patch()
    require_fixed_map(__name__)
    from ..conflict import typed_conflicts as tc
    from ..conflict.dramp_terms import dramp_activity_states
    from ..conflict.organism import normalise
    from .headline_split import org_match
    from .hard_case_sheet import load_primary
    from . import type_a_partition as tap
    from .type_a_kinds import make_kind
    from .type_a_sensitivity import b2_checker, distinct_type_a

    cfg = dict(tap.CONFIGS)["C6_species_match"]
    tap.configure(**cfg)

    # --- the cells, as type_a_partition builds them -------------------------
    src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
           "dbaasp": tc.assertions_dbaasp()}
    kind, b2 = make_kind(src), b2_checker()
    cells = distinct_type_a(src)
    kept = [c for c in cells if b2(c) is None]
    a_cells = [c for c in kept if kind(c) == "a"]
    ref = json.loads((OUT / "type_a_partition.json").read_text(encoding="utf-8"))
    ref_n = ref["configurations"]["C6_species_match"]["type_a_category_a"]
    assert len(a_cells) == ref_n == 393, (len(a_cells), ref_n)

    # --- token tables --------------------------------------------------------
    db_idx, db_scan = dbaasp_index(tc, normalise)
    bm_idx, bm_scan, bm_cols, bm_rows, bm_unparsed = dbamp_index(tc, normalise)
    from .same_paper_partition import dramp_pmids
    dr_idx, dr_scan, dr_recs, dr_parity = dramp_index(normalise, dramp_pmids())
    index = {"dbaasp": db_idx, "dbamp": bm_idx, "dramp": dr_idx}
    rng = np.random.default_rng(SEED)

    # --- step 1 ----------------------------------------------------------------
    pairs, pure = pure_bound_pairs(db_idx)
    assert len(pairs) == 74162 and len(pure) == 15845, (len(pairs), len(pure))
    phantom = {k for k in pairs if k[0] == ""}
    phantom_pure = {k for k in pure if k[0] == ""}
    pure = {k: v for k, v in pure.items() if k[0] != ""}      # joinable pairs only
    step1 = {
        "1a_where_the_relation_lives": {
            "dramp": {
                "structure": "flat xlsx; no column holds a relation; it is carried inside the free-text "
                             "Target_Organism string as MEASURE<rel>value unit in a parenthetical",
                "files": dramp_column_scan(),
                "primary_records_parsed": len(dr_recs),
                "target_organism_measurement_tokens_by_relation": {
                    k: v for k, v in dr_scan.items() if k in ("gt", "lt", "eq")},
                "organism_entries_without_a_parsed_measurement": dr_scan["none"],
                "of_which_a_dose_with_no_relation_sign_that_the_typer_never_reads": {
                    "parentheticals_with_a_dose_unit": dr_scan["unparsed_with_a_dose"],
                    "of_which_with_a_measure_word_(MIC, IC50, ...)": dr_scan["unparsed_with_a_dose_and_a_measure_word"],
                    "of_which_readable_as_measure_value_unit": dr_scan["bare_value_no_relation_sign"]},
                "of_which_parenthetical_contains_digits": dr_scan["parenthetical_with_digits_unparsed"],
                "parser_identical_to_dramp_evidence_parse": dict(dr_parity)},
            "dbamp": {
                "structure": "bulk pepinfo xlsx, 8 columns, none holds a relation; it is carried inside the "
                             "free-text Targets string as (MEASURE=<rel>value unit) per organism",
                "rows": bm_rows,
                "columns_with_relation_symbols": dict(bm_cols),
                "targets_measurement_tokens_by_relation": {k: v for k, v in bm_scan.items() if k in ("eq", "gt", "lt", "range")},
                "target_pieces_without_a_measurement": bm_scan["none"],
                "of_which_a_dose_unit_is_present": bm_scan["unparsed_with_a_dose"],
                "of_which_with_a_measure_word": bm_scan["unparsed_with_a_dose_and_a_measure_word"],
                "sample_pieces_with_digits_but_no_parsed_measurement": bm_unparsed},
            "dbaasp_for_comparison": {
                "structure": "JSON; concentration is a free-text string field carrying the relation; the "
                             "numeric 'activity' field of the API drops it (notes 36b)",
                "measurement_rows_by_relation": dict(db_scan)}},
        "pure_bound_pairs": {"pairs_total": len(pairs), "pure_bound_anchor": 15845,
                             "of_which_keyed_on_an_empty_sequence_(join to nothing)": {
                                 "pairs": len(phantom), "pure_bound": len(phantom_pure)},
                             "pure_bound_joinable_used_here": len(pure),
                             "anchor": "inter_study_disagreement.json: 74,162 / 15,845"},
        "1b_records_on_pure_bound_pairs": {
            "dramp": step1b(pure, dr_idx, "dramp", rng),
            "dbamp": step1b(pure, bm_idx, "dbamp", rng)},
    }
    pure_ext = pure_bound_pairs_ext(db_idx)
    step1["pure_bound_pairs_extended_to_note_ceilings"] = {
        "pairs": len(pure_ext), "added_over_the_anchor_population": len(set(pure_ext) - set(pure)),
        "1b": {"dramp": step1b(pure_ext, dr_idx, "dramp", rng),
               "dbamp": step1b(pure_ext, bm_idx, "dbamp", rng)}}

    # --- steps 2 and 3 ----------------------------------------------------------
    claims = defaultdict(list)
    for rec in load_primary():
        for axis, st in dramp_activity_states(rec["activity_raw"]).items():
            if st == "positive":
                claims[(rec["sequence"], axis)].append(rec["dramp_id"])

    def side_tokens(db, seq, org, activity, state, mkey_exclude=None, neg_key=None):
        toks = [t for t in index[db].get((seq, org), []) if t.axis == activity]
        if db == "dramp":
            if state == "positive":
                ids = set(claims.get((seq, activity), []))
                return [t for t in toks if t.rid in ids and t.rel in ("eq", "lt", "range", "gt")]
            return []
        toks = [t for t in toks if t.state == state]
        if mkey_exclude is not None:
            toks = [t for t in toks if t.mkey is None or t.mkey not in mkey_exclude]
        if neg_key is not None:
            toks = [t for t in toks if t.mkey == neg_key]
        return toks

    def keyset(db, seq):
        return frozenset(t.mkey for ts in (v for (s, _o), v in index[db].items() if s == seq)
                         for t in ts if t.mkey)

    by_seq = {db: defaultdict(list) for db in index}
    for db, ix in index.items():
        for (s, o), ts in ix.items():
            by_seq[db][s].append((o, ts))

    def keys_for(db, seq):
        return frozenset(t.mkey for o, ts in by_seq[db].get(seq, []) for t in ts if t.mkey)

    rows, null_items = [], []
    for c in a_cells:
        org = c.matched_organism
        # the positive side drops rows whose measurement the other database also holds
        neg_all = keys_for(c.negative_db, c.sequence)
        pos = side_tokens(c.positive_db, c.sequence, org, c.activity, "positive", mkey_exclude=neg_all)
        if c.negative_measurement is not None:
            neg = side_tokens(c.negative_db, c.sequence, org, c.activity, "negative", neg_key=c.negative_measurement)
        else:
            # a negative row with no measurement key: concentration "NA" plus a note. Every
            # such row of the pair stands for the cell; its ceiling, if the note names one,
            # was parsed into the token.
            neg = [t for t in index[c.negative_db].get((c.sequence, org), [])
                   if t.axis == c.activity and t.state == "negative" and t.mkey is None]
        bounds_here = [t for db in index for t in index[db].get((c.sequence, org), []) if t.rel == "gt"]
        neg_bound = [t for t in neg if t.rel == "gt"]
        neg_has_value = bool(neg_bound)
        pos_eq = [t for t in pos if t.rel == "eq"]
        pos_lt = [t for t in pos if t.rel == "lt"]
        pos_gt = [t for t in pos if t.rel == "gt"]
        pos_range = [t for t in pos if t.rel == "range"]
        own_ids = {(t.db, t.rid) for t in neg_bound}

        def hits(vals, same, restrict=None):
            out = []
            for p in vals:
                for b in bounds_here:
                    if same(p, b) and (restrict is None or restrict(p, b)):
                        out.append((p, b))
            return out
        same_meas = lambda p, b: (p.measure or "").upper() == (b.measure or "").upper()
        h = hits(pos_eq, same_value)
        h_own = [(p, b) for p, b in h if (b.db, b.rid) in own_ids or any(same_value(b, n) for n in neg_bound)]
        h_other = [(p, b) for p, b in h if (p, b) not in h_own]
        h_meas = hits(pos_eq, same_value, same_meas)
        h_anyunit = hits(pos_eq, same_number)
        h_broad = hits(pos_eq + pos_lt + pos_range, same_value)

        def article(p, b):
            if not p.pmids or not b.pmids:
                return "unknown"
            return "same" if p.pmids & b.pmids else "different"
        arts = [article(p, b) for p, b in h]
        rels = [strain_rel(p, b) for p, b in h]
        remaining = [p for p in pos_eq + pos_lt + pos_range
                     if not any(same_value(p, b) for b in bounds_here)]
        vanishes = bool(h) and not remaining
        # strict: the bound is held for the same strain as the positive value, or neither
        # record names a strain (a different strain is a different organism)
        strict_b = [b for (p, b), r_ in zip(h, rels) if r_ in ("same", "unknown")]
        remaining_strict = [p for p in pos_eq + pos_lt + pos_range
                            if not any(same_value(p, b) for b in strict_b)]
        rows.append({
            "negative_bound_via": sorted({t.via for t in neg_bound}),
            "hit_articles": arts,
            "hit_same_article": "same" in arts,
            "would_vanish_if_equal_values_were_bounds": vanishes,
            "hit_strain_relations": rels,
            "hit_same_strain": "same" in rels,
            "hit_strict_same_or_unnamed_strain": any(r_ in ("same", "unknown") for r_ in rels),
            "hit_strict_and_same_article": any(r_ in ("same", "unknown") and a_ == "same"
                                               for r_, a_ in zip(rels, arts)),
            "hit_same_strain_and_same_article": any(r_ == "same" and a_ == "same"
                                                    for r_, a_ in zip(rels, arts)),
            "would_vanish_strict": bool(strict_b) and not remaining_strict,
            "hit_bound_from_another_database": any(b.db != p.db for p, b in h),
            "_hits": [(p, b, a_, r_) for (p, b), a_, r_ in zip(h, arts, rels)],
            "hit_article_unknown_only": bool(arts) and set(arts) == {"unknown"},
            "sequence": c.sequence, "activity": c.activity, "organism": org,
            "positive_db": c.positive_db, "negative_db": c.negative_db,
            "positive_tokens": [(t.db, t.rid, t.measure, t.rel, t.value, t.unit) for t in pos],
            "negative_tokens": [(t.db, t.rid, t.measure, t.rel, t.value, t.unit) for t in neg],
            "negative_measurement_key": c.negative_measurement,
            "negative_side_is_a_bound": neg_has_value,
            "negative_side_has_no_value": not neg_has_value,
            "positive_side_has_a_lt_bound": bool(pos_lt),
            "positive_side_has_a_gt_bound": bool(pos_gt),
            "positive_side_has_an_exact_value": bool(pos_eq),
            "positive_side_has_any_number": bool(pos),
            "equal_to_a_bound_any_source": bool(h),
            "equal_to_own_negative_bound": bool(h_own),
            "equal_to_another_bound": bool(h_other and not h_own),
            "equal_same_measure_only": bool(h_meas),
            "equal_ignoring_unit": bool(h_anyunit),
            "equal_incl_lt_and_range": bool(h_broad),
            "bound_matches": [(p.db, p.rid, p.measure, p.value, p.unit, "<-", b.db, b.rid, b.measure, b.rel,
                               b.value, b.unit, b.via, a_, r_) for (p, b), a_, r_ in zip(h, arts, rels)][:6],
            "bounds_held_for_the_pair": [(t.db, t.rid, t.measure, t.value, t.unit) for t in bounds_here][:12],
            "evidence": c.evidence,
        })
        if pos_eq:
            null_items.append((c.activity, c.positive_db,
                               [(t.unit, t.value) for t in pos_eq],
                               [(b.value, b.unit) for b in bounds_here]))

    n = len(rows)
    cnt = lambda key: sum(1 for r in rows if r[key])
    # permutation null: shuffle the positive-side value sets among cells of the same
    # activity and the same unit signature; the bound sets stay with their cells
    groups = defaultdict(list)
    for i, (act, _db, pv, _b) in enumerate(null_items):
        groups[(act, frozenset(u for u, _ in pv))].append(i)
    draws = []
    for _ in range(DRAWS):
        k = 0
        for ix in groups.values():
            perm = rng.permutation(len(ix))
            for j, i in enumerate(ix):
                pv = null_items[ix[perm[j]]][2]
                bs = null_items[i][3]
                if any(u == bu and math.isclose(v, bx, rel_tol=1e-6, abs_tol=1e-9) for u, v in pv for bx, bu in bs):
                    k += 1
        draws.append(k)

    def share(x):
        return {"n": x, "of": n, "share": x / n}
    by_pos_db = Counter(r["positive_db"] for r in rows)
    step2 = {
        "type_a_cells": n,
        "positive_db": dict(by_pos_db),
        "negative_db": dict(Counter(r["negative_db"] for r in rows)),
        "negative_side_is_a_censored_bound": share(cnt("negative_side_is_a_bound")),
        "negative_side_has_no_value_(label_or_bare_note)": share(cnt("negative_side_has_no_value")),
        "negative_bound_carried_in": dict(Counter("+".join(r["negative_bound_via"]) or "none" for r in rows)),
        "positive_side_has_a_greater_than_bound": share(cnt("positive_side_has_a_gt_bound")),
        "positive_side_has_a_less_than_bound": share(cnt("positive_side_has_a_lt_bound")),
        "positive_side_has_an_exact_value": share(cnt("positive_side_has_an_exact_value")),
        "positive_side_has_no_number_we_can_read": share(sum(1 for r in rows if not r["positive_side_has_any_number"])),
        "bound_on_both_sides_(neg_gt_and_pos_lt_or_gt)": share(sum(
            1 for r in rows if r["negative_side_is_a_bound"] and (r["positive_side_has_a_lt_bound"] or r["positive_side_has_a_gt_bound"]))),
        "bound_on_the_positive_side_only": share(sum(
            1 for r in rows if not r["negative_side_is_a_bound"] and (r["positive_side_has_a_lt_bound"] or r["positive_side_has_a_gt_bound"]))),
        "no_censored_bound_on_either_side": share(sum(
            1 for r in rows if not r["negative_side_is_a_bound"] and not r["positive_side_has_a_lt_bound"] and not r["positive_side_has_a_gt_bound"])),
    }
    step3 = {
        "definition": "a positive-side exact numeric value (same number, same unit) equals a '>X' or "
                      "'not active up to X' held for the same (sequence, species) pair by DBAASP, dbAMP or DRAMP",
        "primary_equal_to_a_bound_any_source": share(cnt("equal_to_a_bound_any_source")),
        "of_which_equal_to_the_cells_own_negative_side_bound": share(cnt("equal_to_own_negative_bound")),
        "of_which_equal_only_to_another_bound": share(cnt("equal_to_another_bound")),
        "primary_hits_whose_bound_is_held_by_another_database": cnt("hit_bound_from_another_database"),
        "primary_hits_matched_only_by_a_bound_inside_the_same_database_(same_record_pooling)": sum(
            1 for r in rows if r["equal_to_a_bound_any_source"] and not r["hit_bound_from_another_database"]),
        "of_the_primary_hits_the_two_records_cite": {
            "the_same_article": cnt("hit_same_article"),
            "no_shared_article": sum(1 for r in rows if r["equal_to_a_bound_any_source"]
                                     and not r["hit_same_article"] and not r["hit_article_unknown_only"]),
            "article_unknown_on_a_side_(no_PMID)": cnt("hit_article_unknown_only")},
        "cells_whose_every_positive_value_equals_a_bound_(vanish_if_restored)": share(cnt("would_vanish_if_equal_values_were_bounds")),
        "REFINEMENT_strain_level": {
            "note": "species-level cells pool strains; a bound on one strain and a value on another is not "
                    "a substituted bound. 'strain' = digit-bearing designations in the organism string.",
            "primary_hits_by_best_strain_relation": {
                "same_strain": cnt("hit_same_strain"),
                "no_strain_named_on_a_side": sum(1 for r in rows if r["equal_to_a_bound_any_source"]
                                                 and not r["hit_same_strain"]
                                                 and "unknown" in r["hit_strain_relations"]),
                "different_strain_only": sum(1 for r in rows if r["equal_to_a_bound_any_source"]
                                             and not r["hit_strict_same_or_unnamed_strain"])},
            "strict_hits_(same_or_unnamed_strain)": share(cnt("hit_strict_same_or_unnamed_strain")),
            "strict_and_the_records_cite_the_same_article": share(cnt("hit_strict_and_same_article")),
            "same_strain_and_same_article": share(cnt("hit_same_strain_and_same_article")),
            "strict_hits_that_vanish_if_restored": share(cnt("would_vanish_strict"))},
        "sensitivity_same_measure_only": share(cnt("equal_same_measure_only")),
        "sensitivity_ignoring_unit": share(cnt("equal_ignoring_unit")),
        "sensitivity_incl_lt_and_range_values": share(cnt("equal_incl_lt_and_range")),
        "by_positive_db": {db: {"cells": by_pos_db[db],
                                "equal": sum(1 for r in rows if r["positive_db"] == db and r["equal_to_a_bound_any_source"])}
                           for db in by_pos_db},
        "permutation_null": {"cells_with_an_exact_positive_value": len(null_items),
                             "mean": float(np.mean(draws)), "p97.5": float(np.percentile(draws, 97.5)),
                             "max": int(np.max(draws)), "draws": DRAWS, "seed": SEED,
                             "shuffled": "positive-side value sets among cells of the same activity and unit set; "
                                         "bound sets stay with their cells"},
        "decision_rule": ">= 20% combine the papers; < 5% stay separate; between: decide together",
    }
    out = {"population": "Type A category (a) cells of the ref-3 candidate (C6_species_match), "
                         "distinct by (sequence, class, matched organism, negative measurement), (b2) removed",
           "join_key": "(sequence as written, canonical species) at species level",
           "cells_reproduced": {"count": n, "type_a_partition_C6": ref_n},
           "step1": step1, "step2": step2, "step3": step3}
    flagged = []
    for r in rows:
        if not r["equal_to_a_bound_any_source"]:
            continue
        order = {"same": 0, "unknown": 1, "different": 2}
        p, b, a_, r_ = sorted(r["_hits"], key=lambda x: (order[x[3]], x[2] != "same"))[0]
        flagged.append({
            "sequence": r["sequence"], "activity": r["activity"], "organism": r["organism"],
            "positive_record": f"{p.db}:{p.rid}", "positive_organism_string_digits": " ".join(sorted(p.strain)),
            "positive_value": f"{p.measure}={p.value:g} {p.unit}", "positive_pmids": " ".join(sorted(p.pmids)),
            "bound_record": f"{b.db}:{b.rid}", "bound_organism_string_digits": " ".join(sorted(b.strain)),
            "bound_value": f"{b.measure}>{b.value:g} {b.unit} (in {b.via})", "bound_pmids": " ".join(sorted(b.pmids)),
            "same_article": a_, "strain_relation": r_, "positive_db": r["positive_db"],
            "negative_db": r["negative_db"], "cell_vanishes_if_restored": r["would_vanish_if_equal_values_were_bounds"],
            "n_hits_in_cell": len(r["_hits"])})
    for r in rows:
        r.pop("_hits", None)
    with atomic_open(OUT / "laundering_check_flagged.csv", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(flagged[0]))
        w.writeheader()
        w.writerows(flagged)
    with atomic_open(OUT / "laundering_check.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False, default=str)
    with atomic_open(OUT / "laundering_check_cells.csv", newline="") as fh:
        w = csv.writer(fh)
        cols = ["sequence", "activity", "organism", "positive_db", "negative_db", "positive_tokens", "negative_tokens",
                "negative_side_is_a_bound", "positive_side_has_a_lt_bound", "equal_to_a_bound_any_source",
                "equal_to_own_negative_bound", "equal_to_another_bound", "equal_same_measure_only",
                "equal_ignoring_unit", "equal_incl_lt_and_range", "bound_matches", "bounds_held_for_the_pair"]
        w.writerow(cols)
        for r in rows:
            w.writerow([json.dumps(r[c], ensure_ascii=False, default=str) if isinstance(r[c], (list, tuple)) else r[c]
                        for c in cols])
    print(json.dumps({"step2": step2, "step3": {k: v for k, v in step3.items()}}, indent=1, default=str))
    print("-> laundering_check.json, laundering_check_cells.csv, laundering_check_flagged.csv")


if __name__ == "__main__":
    main()
