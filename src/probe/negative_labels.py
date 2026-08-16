"""§A PROBE — can each database express a `negative` label, and how often?

This is a *probe*, not the normalisation pipeline. It answers two questions
cheaply, on the cached raw data, before we commit weeks to Phase 2:

  Q1. For each database: can a record express "tested and found inactive"?
      By what field or mechanism, and how many records actually do?
  Q2. Rough exact-match count of sequences present in >=2 databases where one
      asserts `positive` and another asserts `negative`.

Deliberately rough. Exact string match on sequence, no near-matching, no
normalisation refinement. An order of magnitude is the goal.

Two rules it does honour, because getting them wrong would bias the answer:
  * Sequence keys are CASE-SENSITIVE (decision B2). Lowercase encodes D-form in
    DBAASP; folding case would merge distinct molecules and manufacture
    conflicts. The counterfactual is measured explicitly rather than assumed.
  * DRAMP patent entries are a separate stratum (decision B3) and are excluded
    from the primary counts.

Run:  .venv\\Scripts\\python.exe -m src.probe.negative_labels
"""

from __future__ import annotations

import io
import json
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl

from ..utils.config import REPO_ROOT, resolve_path

RAW = resolve_path("raw")
OUT = resolve_path("tables")

# --- Distinguishing "asserted inactive" from "never annotated" ---------------
# These patterns are the whole ballgame. A phrase like "No hemolysis information
# found in the reference" means UNLABELLED — nobody looked. A phrase like "No
# hemolytic activity was detected" means NEGATIVE — somebody looked and found
# nothing. Conflating them is the single error that would fabricate a headline.

# Matches first. If a value says "no information/data found", it is unlabelled
# regardless of what else it contains.
UNLABELLED_PAT = re.compile(
    r"no\s+\w*\s*(information|data)\b"
    r"|not\s+(available|found|included)"
    r"|to\s+be\s+determined",
    re.I,
)

# Genuine assertions of absence of activity.
NEGATIVE_PAT = re.compile(
    r"\bnon[-\s]?(anti)?(microbial|bacterial|hemolytic|toxic|cytotoxic)"
    r"|\bno\s+(detectable\s+|significant\s+|adverse\s+|observable\s+)?"
    r"(hemolytic|haemolytic|cytotoxic|antimicrobial|antibacterial|inhibit\w*)"
    r"|\b(did\s+not|does\s+not|was\s+not|were\s+not)\s+"
    r"(show|exhibit|display|cause|induce|inhibit|detect)"
    r"|\bno\s+(activity|effect|inhibition|hemolysis|haemolysis|cytotoxicity)\b"
    r"|\binactive\b",
    re.I,
)


def classify_freetext(value: str | None) -> str:
    """Map a free-text annotation to a label state."""
    if value is None:
        return "unlabelled"
    v = str(value).strip()
    if not v:
        return "unlabelled"
    if UNLABELLED_PAT.search(v):
        return "unlabelled"
    if NEGATIVE_PAT.search(v):
        return "negative"
    return "positive"


# ============================================================================
# DRAMP
# ============================================================================

def load_dramp() -> dict:
    """Returns {stratum: {sequence: {activity: state}}} plus mechanism notes."""
    out = {}
    for stratum, filename in [("general", "general_amps.xlsx"),
                              ("clinical", "clinical_amps.xlsx"),
                              ("patent", "patent_amps.xlsx")]:
        path = RAW / "dramp" / filename
        if not path.exists():
            continue
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))

        def col(name):
            return header.index(name) if name in header else None

        i_seq = col("Sequence")
        i_act = col("Activity")
        i_hem = col("Hemolytic_activity")
        i_cyt = col("Cytotoxicity")
        i_ste = col("Stereochemistry")
        i_shape = col("Linear/Cyclic/Branched")

        records = {}
        stereo = Counter()
        shape = Counter()
        for row in it:
            seq = row[i_seq] if i_seq is not None else None
            if not seq:
                continue
            seq = str(seq).strip()
            if not seq:
                continue

            activity_text = str(row[i_act]) if i_act is not None and row[i_act] else ""
            states = {}

            # Antibacterial axis: DRAMP writes an explicit "Non-antibacterial" /
            # "Non-antimicrobial" term into the comma-separated Activity list.
            terms = [t.strip() for t in re.split(r"[,;]", activity_text) if t.strip()]
            lowered = [t.lower() for t in terms]
            if any(t.startswith("non-anti") or t.startswith("non anti") for t in lowered):
                states["antibacterial"] = "negative"
            elif any("antibacterial" in t or "antimicrobial" in t or "antimrobial" in t
                     for t in lowered):
                states["antibacterial"] = "positive"
            else:
                states["antibacterial"] = "unlabelled"

            if any("antifungal" in t for t in lowered):
                states["antifungal"] = "positive"
            if any("antiviral" in t for t in lowered):
                states["antiviral"] = "positive"

            if i_hem is not None:
                states["hemolytic"] = classify_freetext(row[i_hem])
            if i_cyt is not None:
                states["cytotoxic"] = classify_freetext(row[i_cyt])

            records[seq] = states
            if i_ste is not None and row[i_ste]:
                stereo[str(row[i_ste]).strip()] += 1
            if i_shape is not None and row[i_shape]:
                shape[str(row[i_shape]).strip()] += 1

        wb.close()
        out[stratum] = {"records": records, "stereochemistry": stereo, "shape": shape}
    return out


# ============================================================================
# dbAMP
# ============================================================================

ACTIVITY_FILE_MAP = {
    "dbAMP_Antibacterial.fasta": "antibacterial",
    "dbAMP_AntiGram_p.fasta": "antibacterial",
    "dbAMP_AntiGram_n.fasta": "antibacterial",
    "dbAMP_Antifungal.fasta": "antifungal",
    "dbAMP_Antiviral.fasta": "antiviral",
    "dbAMP_Antiparasitic.fasta": "antiparasitic",
    "dbAMP_Antibiofilm.fasta": "antibiofilm",
    "dbAMP_Hemolytic.fasta": "hemolytic",
    "dbAMP_Cytotoxin.fasta": "cytotoxic",
    "dbAMP_Cytolytic.fasta": "cytotoxic",
}


def read_fasta(path: Path) -> dict[str, str]:
    """id -> sequence. Case preserved."""
    seqs, header, buf = {}, None, []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if header is not None:
                    seqs[header] = "".join(buf)
                header, buf = line[1:].strip(), []
            elif line:
                buf.append(line.strip())
    if header is not None:
        seqs[header] = "".join(buf)
    return seqs


def load_dbamp() -> dict:
    base = RAW / "dbamp"
    records: dict[str, dict[str, str]] = defaultdict(dict)

    for fname, activity in ACTIVITY_FILE_MAP.items():
        path = base / "activity" / fname
        if not path.exists():
            continue
        for seq in read_fasta(path).values():
            if seq:
                records[seq][activity] = "positive"

    # The bulk table: sequences present but with no activity-file membership are
    # `unlabelled`, never `negative` — dbAMP has no field that asserts absence.
    targets_with_mic = 0
    total_bulk = 0
    zip_path = base / "dbAMP2024.zip"
    if zip_path.exists():
        with zipfile.ZipFile(zip_path) as zf:
            data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
        wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        i_seq, i_tgt = header.index("Seq"), header.index("Targets")
        for row in it:
            seq = row[i_seq]
            if not seq:
                continue
            total_bulk += 1
            seq = str(seq).strip()
            records.setdefault(seq, {})
            if row[i_tgt] and re.search(r"MIC\s*[=<>]", str(row[i_tgt]), re.I):
                targets_with_mic += 1
        wb.close()

    return {"records": dict(records), "bulk_rows": total_bulk,
            "targets_with_embedded_mic": targets_with_mic}


# ============================================================================
# DBAASP
# ============================================================================

# A concentration recorded as ">64" means: tested up to 64, no inhibition seen.
# That is DBAASP's main explicit negative assertion. It also records some
# negatives as concentration "NA" with a free-text note ("Not active up to
# 100 micro g/ml"), so the note is checked too.
GREATER_THAN = re.compile(r"^\s*>\s*=?\s*[\d.]+")
NOT_ACTIVE_NOTE = re.compile(
    r"not\s+active|no\s+(activity|inhibition|lysis|hemolysis|haemolysis)"
    r"|inactive|non[-\s]?(hemolytic|haemolytic|toxic)",
    re.I,
)

# DBAASP's targetActivities mix bacteria, fungi, viruses, parasites and cancer
# cell lines in one list. Counting them all as "antibacterial" is wrong — an
# IC50 against a leukemia line says nothing about bacterial activity. These
# patterns split the axes. Anything matching a non-bacterial pattern is excluded
# from the antibacterial axis rather than guessed at.
FUNGAL = re.compile(
    r"candida|aspergillus|cryptococc|saccharomyces|fusarium|penicillium"
    r"|trichophyton|malassezia|rhizopus|microsporum|trichosporon|yeast|mucor",
    re.I,
)
VIRAL = re.compile(r"virus|hiv|influenza|herpes|sars|hepatitis|hcv|hsv", re.I)
PARASITIC = re.compile(
    r"plasmodium|leishmania|trypanosoma|toxoplasma|giardia|entamoeba"
    r"|acanthamoeba|babesia|schistosoma",
    re.I,
)
MAMMALIAN_CELL = re.compile(
    r"carcinoma|leukemi|lymphoma|melanoma|sarcoma|erythrocyte|\brbc\b|blood cell"
    r"|hela|jurkat|mcf|hl-?60|a549|hek|vero|fibroblast|keratinocyte|huvec"
    r"|\bcells?\b|embryo|hepatocyte|macrophage|lymphocyte|3t3|caco|hacat",
    re.I,
)
# Potency measures that mean "inhibits bacterial growth".
BACTERIAL_MEASURES = {"MIC", "MBC", "MIC50", "MIC90", "MBC50", "MBC90"}
ERYTHROCYTE = re.compile(r"erythrocyte|\brbc\b|red blood", re.I)

# Hemolysis needs its own rule. In DBAASP the `concentration` on a hemolysis row
# is the concentration TESTED, not a verdict — the outcome is in
# `activityMeasureForLysisValue` ("0% Hemolysis", "50% Hemolysis", ...). Reading
# a bare concentration as "this peptide is hemolytic" is wrong: it says only
# that somebody measured hemolysis at that dose.
LYSIS_PCT = re.compile(r"([\d.]+)\s*%\s*hemolysis", re.I)
# Above this much lysis we call the peptide hemolytic. It is a threshold, so it
# belongs in config.yaml before this leaves probe status.
HEMOLYSIS_POSITIVE_PCT = 50.0


def hemolysis_state(row: dict) -> str | None:
    """positive / negative / None for one erythrocyte row."""
    conc = str(row.get("concentration") or "").strip()
    note = str(row.get("note") or "")
    lysis = str(row.get("activityMeasureForLysisValue") or "")

    if GREATER_THAN.match(conc):
        return "negative"          # endpoint never reached up to the dose tested
    if NOT_ACTIVE_NOTE.search(note):
        return "negative"

    m = LYSIS_PCT.search(lysis)
    if m:
        pct = float(m.group(1))
        if pct == 0:
            return "negative"
        if pct >= HEMOLYSIS_POSITIVE_PCT and re.match(r"^\s*[\d.]", conc):
            return "positive"
        return None                # measurable but sub-threshold — not a verdict
    return None                    # no outcome recorded; cannot tell


def target_axis(species_name: str | None) -> str:
    """Which activity axis does this target belong to?"""
    if not species_name:
        return "unknown"
    s = str(species_name)
    if FUNGAL.search(s):
        return "antifungal"
    if VIRAL.search(s):
        return "antiviral"
    if PARASITIC.search(s):
        return "antiparasitic"
    if MAMMALIAN_CELL.search(s):
        return "mammalian"
    return "antibacterial"


def activity_state(concentration, note) -> str | None:
    """positive / negative / None (uninformative) for a single measurement row."""
    c = str(concentration).strip() if concentration is not None else ""
    n = str(note).strip() if note else ""
    if GREATER_THAN.match(c):
        return "negative"
    if NOT_ACTIVE_NOTE.search(n):
        return "negative"
    if not c or c.upper() in {"NA", "N/A", "-", "NONE"}:
        return None
    if re.match(r"^\s*[\d.]", c):
        return "positive"
    return None


def load_dbaasp() -> dict:
    path = RAW / "dbaasp" / "peptides_detail.jsonl"
    records: dict[str, dict[str, str]] = {}
    n_records = 0
    n_with_activities = 0
    gt_activities = 0
    total_activities = 0
    lowercase_seqs = 0
    unusual_aa = 0
    cyclic = 0

    if not path.exists():
        return {"records": {}, "available": False}

    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue          # truncated tail of an in-flight download
            n_records += 1

            seqs = []
            if rec.get("sequence"):
                seqs.append(str(rec["sequence"]).strip())
            for mono in rec.get("monomers") or []:
                if mono.get("sequence"):
                    seqs.append(str(mono["sequence"]).strip())
            if not seqs:
                continue

            if rec.get("unusualAminoAcids"):
                unusual_aa += 1
            if rec.get("intrachainBonds"):
                cyclic += 1
            if any(any(c.islower() for c in s) for s in seqs):
                lowercase_seqs += 1

            acts = rec.get("targetActivities") or []
            if acts:
                n_with_activities += 1

            # Per-axis tallies. A peptide that inhibits E. coli but not S. aureus
            # is still antibacterial-positive: `positive` wins over `negative`
            # within an axis, so only an all-negative record reads as negative.
            axis_seen: dict[str, set[str]] = defaultdict(set)

            for a in acts:
                total_activities += 1
                measure = (a.get("activityMeasureGroup") or {}).get("name")
                species = (a.get("targetSpecies") or {}).get("name")
                axis = target_axis(species)
                if axis in {"mammalian", "unknown"}:
                    continue
                if axis == "antibacterial" and measure not in BACTERIAL_MEASURES:
                    continue          # e.g. an IC50 against a bacterium is not an MIC
                st = activity_state(a.get("concentration"), a.get("note"))
                if st is None:
                    continue
                if st == "negative":
                    gt_activities += 1
                axis_seen[axis].add(st)

            # Hemolysis lives in its own list, keyed by target cell.
            for h in rec.get("hemoliticCytotoxicActivities") or []:
                cell = (h.get("targetCell") or {}).get("name")
                if not cell or not ERYTHROCYTE.search(cell):
                    continue          # cytotoxicity against a cell line, not hemolysis
                st = hemolysis_state(h)
                if st is not None:
                    axis_seen["hemolytic"].add(st)

            if rec.get("antibiofilmActivities"):
                axis_seen["antibiofilm"].add("positive")

            states = {}
            for axis, seen in axis_seen.items():
                states[axis] = "positive" if "positive" in seen else "negative"

            for s in seqs:
                if not s:
                    continue
                entry = records.setdefault(s, {})
                # a sequence can appear as a monomer of several entries; positive wins
                for axis, st in states.items():
                    if entry.get(axis) != "positive":
                        entry[axis] = st

    return {
        "records": records,
        "available": True,
        "n_records": n_records,
        "n_with_activities": n_with_activities,
        "total_activity_rows": total_activities,
        "greater_than_activity_rows": gt_activities,
        "records_with_lowercase": lowercase_seqs,
        "records_with_unusual_aa": unusual_aa,
        "records_with_intrachain_bonds": cyclic,
    }


# ============================================================================
# Conflict counting
# ============================================================================

def count_conflicts(db_records: dict[str, dict[str, dict[str, str]]],
                    fold_case: bool = False) -> dict:
    """Strict conflicts: >=1 db says positive AND >=1 db says negative."""
    index: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    for db, recs in db_records.items():
        for seq, states in recs.items():
            key = seq.upper() if fold_case else seq
            index[key][db] = states

    shared = {k: v for k, v in index.items() if len(v) >= 2}
    conflicts = defaultdict(list)
    complementary = Counter()
    concordant = Counter()
    by_pair = Counter()
    overlap = Counter()

    for seq, per_db in shared.items():
        for a in sorted(per_db):
            for b in sorted(per_db):
                if a < b:
                    overlap[f"{a}|{b}"] += 1
        activities = {a for states in per_db.values() for a in states}
        for act in activities:
            states = {db: s[act] for db, s in per_db.items() if act in s}
            vals = set(states.values())
            if "positive" in vals and "negative" in vals:
                conflicts[act].append((seq, states))
                pos = sorted(d for d, s in states.items() if s == "positive")
                neg = sorted(d for d, s in states.items() if s == "negative")
                for p in pos:
                    for n in neg:
                        by_pair[f"{p}(+) vs {n}(-)"] += 1
            elif "positive" in vals and "unlabelled" in vals:
                complementary[act] += 1
            elif len(vals - {"unlabelled"}) == 1 and len(states) >= 2:
                concordant[act] += 1

    return {
        "sequences_total": len(index),
        "sequences_in_2plus_dbs": len(shared),
        "pairwise_sequence_overlap": dict(overlap),
        "conflicts_by_activity": {k: len(v) for k, v in conflicts.items()},
        "conflicts_total": sum(len(v) for v in conflicts.values()),
        "conflicts_by_db_pair": dict(by_pair),
        "complementary_by_activity": dict(complementary),
        "concordant_by_activity": dict(concordant),
        "examples": {k: v[:5] for k, v in conflicts.items()},
    }


def main() -> None:
    print("=" * 78)
    print("§A PROBE — negative-label capability and strict conflict rate")
    print("=" * 78)

    dramp = load_dramp()
    dbamp = load_dbamp()
    dbaasp = load_dbaasp()

    report: dict = {"q1_mechanisms": {}, "q2_conflicts": {}}

    # ---- Q1 ----------------------------------------------------------------
    print("\nQ1. Can each database assert 'tested and found inactive'?\n")

    # DRAMP
    primary = {}
    for stratum in ("general", "clinical"):
        primary.update(dramp.get(stratum, {}).get("records", {}))
    dramp_neg = Counter()
    for states in primary.values():
        for act, st in states.items():
            if st == "negative":
                dramp_neg[act] += 1
    print(f"  DRAMP (general+clinical, {len(primary):,} sequences)")
    print(f"    mechanism: explicit 'Non-antibacterial'/'Non-antimicrobial' terms in")
    print(f"               the Activity column; negation phrases in the free-text")
    print(f"               Hemolytic_activity and Cytotoxicity columns.")
    print(f"    negatives: {dict(dramp_neg) or 'none'}")
    report["q1_mechanisms"]["dramp"] = {
        "can_assert_negative": bool(dramp_neg),
        "sequences": len(primary),
        "negatives_by_activity": dict(dramp_neg),
        "mechanism": "explicit Non-* terms in Activity; negation phrases in "
                     "free-text Hemolytic_activity / Cytotoxicity",
    }
    for stratum in ("general", "clinical", "patent"):
        if stratum in dramp:
            s = dramp[stratum]
            report["q1_mechanisms"].setdefault("dramp_strata", {})[stratum] = {
                "sequences": len(s["records"]),
                "stereochemistry": dict(s["stereochemistry"].most_common(8)),
                "shape": dict(s["shape"].most_common(8)),
            }

    # dbAMP
    print(f"\n  dbAMP ({len(dbamp['records']):,} sequences, "
          f"{dbamp['bulk_rows']:,} bulk rows)")
    print(f"    mechanism: NONE. Labels come only from membership in per-activity")
    print(f"               FASTA files, which are positive-only lists. The bulk")
    print(f"               table has 8 columns and no activity/outcome field.")
    print(f"    -> dbAMP can express `positive` or `unlabelled`. Never `negative`.")
    print(f"    note: {dbamp['targets_with_embedded_mic']:,} bulk rows carry an MIC")
    print(f"          value embedded in the free-text Targets column "
          f"(threshold-derivable).")
    report["q1_mechanisms"]["dbamp"] = {
        "can_assert_negative": False,
        "sequences": len(dbamp["records"]),
        "bulk_rows": dbamp["bulk_rows"],
        "targets_with_embedded_mic": dbamp["targets_with_embedded_mic"],
        "mechanism": "none — per-activity FASTA membership is positive-only",
    }

    # DBAASP
    if dbaasp.get("available"):
        print(f"\n  DBAASP ({dbaasp['n_records']:,} detail records parsed, "
              f"{len(dbaasp['records']):,} distinct sequences)")
        print(f"    mechanism: activity concentrations recorded as '>X' — tested up")
        print(f"               to X, no inhibition observed.")
        print(f"    activity rows: {dbaasp['total_activity_rows']:,} total, "
              f"{dbaasp['greater_than_activity_rows']:,} of the '>X' form")
        report["q1_mechanisms"]["dbaasp"] = {
            "can_assert_negative": True,
            "detail_records_parsed": dbaasp["n_records"],
            "sequences": len(dbaasp["records"]),
            "total_activity_rows": dbaasp["total_activity_rows"],
            "greater_than_activity_rows": dbaasp["greater_than_activity_rows"],
            "mechanism": "concentration recorded as '>X' (tested to X, no inhibition)",
            "records_with_lowercase_dform": dbaasp["records_with_lowercase"],
            "records_with_unusual_aa": dbaasp["records_with_unusual_aa"],
            "records_with_intrachain_bonds": dbaasp["records_with_intrachain_bonds"],
        }

    # ---- Q2 ----------------------------------------------------------------
    print("\n" + "-" * 78)
    print("Q2. Strict cross-database conflicts (exact sequence match)\n")

    db_records = {
        "dramp": primary,
        "dbamp": dbamp["records"],
        "dbaasp": dbaasp["records"],
    }
    strict = count_conflicts(db_records, fold_case=False)
    folded = count_conflicts(db_records, fold_case=True)

    print(f"  distinct sequences across all 3 dbs : {strict['sequences_total']:,}")
    print(f"  sequences present in >=2 databases  : {strict['sequences_in_2plus_dbs']:,}")
    print(f"  STRICT CONFLICTS (pos vs neg)       : {strict['conflicts_total']:,}")
    if strict["conflicts_by_activity"]:
        for act, n in sorted(strict["conflicts_by_activity"].items()):
            print(f"      {act:<16} {n:,}")
    print(f"  complementary (pos vs unlabelled)   : "
          f"{sum(strict['complementary_by_activity'].values()):,}")
    print(f"  concordant                          : "
          f"{sum(strict['concordant_by_activity'].values()):,}")

    print("\n  pairwise sequence overlap:")
    for pair, n in sorted(strict["pairwise_sequence_overlap"].items()):
        print(f"      {pair:<16} {n:,}")
    print("\n  conflicts by database pair (which db asserts which):")
    for pair, n in sorted(strict["conflicts_by_db_pair"].items(),
                          key=lambda kv: -kv[1]):
        print(f"      {pair:<26} {n:,}")

    rate = (strict["conflicts_total"] / strict["sequences_in_2plus_dbs"] * 100
            if strict["sequences_in_2plus_dbs"] else 0.0)
    print(f"\n  strict conflict rate among shared sequences: {rate:.3f}%")

    # counterfactual: what naive uppercasing would have done (decision B2)
    delta_shared = folded["sequences_in_2plus_dbs"] - strict["sequences_in_2plus_dbs"]
    delta_conf = folded["conflicts_total"] - strict["conflicts_total"]
    print(f"\n  counterfactual — naive uppercasing would add "
          f"{delta_shared:,} shared sequences and {delta_conf:,} conflicts")

    report["q2_conflicts"] = {
        "case_sensitive": strict,
        "case_folded_counterfactual": folded,
        "strict_conflict_rate_pct": rate,
        "uppercasing_would_add_shared": delta_shared,
        "uppercasing_would_add_conflicts": delta_conf,
    }

    out_path = OUT / "probe_negative_labels.json"
    # examples contain tuples; make them JSON-safe
    def jsonable(o):
        if isinstance(o, dict):
            return {k: jsonable(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [jsonable(v) for v in o]
        return o
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(jsonable(report), fh, indent=2)
    print(f"\n  full report -> {out_path.relative_to(REPO_ROOT)}")

    if not dbaasp.get("available") or dbaasp["n_records"] < 25000:
        print("\n  ** DBAASP detail pull is still in flight "
              f"({dbaasp.get('n_records', 0):,}/25,069). "
              "Re-run this probe when it completes. **")


if __name__ == "__main__":
    main()
