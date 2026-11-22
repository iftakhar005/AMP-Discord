"""TASK 3 — split strict conflicts into Type A, Type B and Type U.

The pooled 10.4% mixes two different phenomena. Reporting them as one number
invites a referee to find a single Type B case, correctly observe that it is not
a contradiction, and then doubt everything else. Splitting turns one contestable
figure into two defensible findings.

  Type A  same peptide, SAME organism, opposite results.
          A factual contradiction: one record is wrong, or the assay conditions
          differed materially. Strongest claim, hardest to dispute.

  Type B  same peptide, DIFFERENT organisms.
          Both statements may be scientifically true — many AMPs are selective.
          Not a biological contradiction. It still matters: the moment these
          records are flattened into the field's binary "is this an AMP?"
          question, the sequence enters training as a positive from one source
          and a negative from another. Type B is evidence that the binary AMP
          label is an ill-posed abstraction — activity is a property of the
          peptide-organism pair, not of the peptide alone.

  Type U  undetermined. At least one side names no organism we can resolve, so
          matching is impossible. Never forced into A or B.

The comparison is parameterised over (source_a, source_b) rather than hard-coded
to specific databases, so a benchmark file or a second measurement-carrying
source can be dropped in without a rewrite.

Run:  .venv\\Scripts\\python.exe -m src.conflict.typed_conflicts
"""

from __future__ import annotations

import io
import json
import logging
import os
import re
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path

import openpyxl

from ..utils.provenance import require_fixed_map, stamped
from ..utils.config import REPO_ROOT, load_config, resolve_path
from .axes import (
    BACTERIAL_MEASURES,
    ERYTHROCYTE,
    activity_state,
    classify_freetext,
    hemolysis_state,
    target_axis,
)
from .dramp_terms import dramp_activity_states, dramp_hemolysis_state
from .organism import Organism, extract_all, normalise, same_organism, split_dbamp_targets

log = logging.getLogger(__name__)

RAW = resolve_path("raw")
OUT = resolve_path("tables")

UNKNOWN_ORG = Organism("", "", "unknown")


@dataclass
class Assertion:
    """One source saying one thing about one peptide, ideally against one organism."""
    db: str
    activity: str
    state: str                    # positive | negative
    organism: Organism = UNKNOWN_ORG
    evidence: str = ""
    # How strong is the claim behind this assertion?
    #   membership   - listed in an activity file; no organism, no measurement
    #   listing      - named as a target, but no measurement given
    #   measurement  - an actual dose-response value
    grade: str = "measurement"
    # (measure, is_greater_than, value) — used to detect the SAME datum appearing
    # in two databases. dbAMP mirrors DBAASP verbatim for 99.1% of the
    # measurements they share, so without this the same measurement is counted
    # as a cross-database contradiction with itself.
    measurement: tuple | None = None
    # PubMed IDs backing this assertion. Lets us ask whether two sources are
    # reporting the SAME experiment (transcription divergence) or different
    # ones (possibly genuine assay-condition differences).
    pmids: frozenset = frozenset()


@dataclass
class TypedConflict:
    sequence: str
    activity: str
    kind: str                     # A_same_organism | B_different_organism | U_undetermined
    positive_db: str
    negative_db: str
    matched_organism: str = ""
    negative_measurement: tuple | None = None
    positive_pmids: list = field(default_factory=list)
    negative_pmids: list = field(default_factory=list)
    shared_pmid: bool = False
    positive_organisms: list[str] = field(default_factory=list)
    negative_organisms: list[str] = field(default_factory=list)
    evidence: list[str] = field(default_factory=list)


# dbAMP packs measurements into the Targets string: "E. coli ATCC 25922 (MIC=>64ug/ml)".
_DBAMP_MEASURE = re.compile(r"\((\w+)\s*=\s*([^)]*)\)")
_LEADING_NUM = re.compile(r">?\s*=?\s*(\d+(?:\.\d+)?)")
_UNIT = re.compile(r"(µg/ml|ug/ml|µM|uM|nM|mM|mg/ml|µg/g)", re.I)


# A measurement parenthetical, with or without '=': "(MIC=2 uM)", "(MIC>128ug/ml)",
# "(IC50 = 15 uM)", "(Not active up to 100 uM)". "(ATCC 29213)" is not one.
_MEAS_PAREN = re.compile(
    r"\(\s*(?:[A-Za-z][A-Za-z0-9]{1,8}\s*(?:=|[<>\u2264\u2265\uff1c\uff1e])[^()]*|not\s+active[^()]*)\)",
    re.I)
_SEG_HEADER = re.compile(r"^\s*([A-Za-z][^:()]{1,60}?)\s*:\s*")
_HEADER_WORDS = re.compile(r"bacteri|gram|fung|yeast|mou?ld|virus|parasit", re.I)


def split_dbamp_segment(part: str) -> list[str]:
    """ref-3: a Targets segment "Gram-positive bacteria: A (MIC=..), B (MIC=..)"
    holds one measurement per organism. ref-2 parses it as ONE assertion with
    the FIRST measurement, silently dropping the rest. Split it into one piece
    per measurement, carrying a section header onto every piece."""
    ms = list(_MEAS_PAREN.finditer(part))
    if len(ms) < 2:
        return [part]
    h = _SEG_HEADER.match(part)
    prefix = h.group(0) if h and _HEADER_WORDS.search(h.group(1)) else ""
    pieces, start = [], 0
    for m in ms:
        piece = part[start:m.end()].strip(" ,;.")
        start = m.end()
        if pieces and prefix:
            piece = prefix + piece
        pieces.append(piece)
    return pieces


def strip_segment_header(part: str) -> str:
    """ref-3: drop a section header ("Gram-negative bacteria:") before naming
    the organism. normalise() reads a header-led string as the group itself,
    so no header-led dbAMP segment could ever match an organism in ref-2."""
    h = _SEG_HEADER.match(part)
    return part[h.end():] if h and _HEADER_WORDS.search(h.group(1)) else part


def parse_dbamp_measurement(part: str):
    """-> (measure, value_string, unit) or (None, None, None) if unmeasured."""
    m = _DBAMP_MEASURE.search(part)
    if not m:
        return None, None, None
    raw = m.group(2).strip().replace(" ", "")
    u = _UNIT.search(raw)
    unit = u.group(1) if u else None
    if unit:
        unit = ("µg/ml" if unit.lower() in {"ug/ml", "µg/ml"}
                else "µM" if unit.lower() in {"um", "µm"} else unit)
    return m.group(1).upper(), raw, unit


def measurement_key(measure: str, value: str):
    """Comparable identity for one measurement, so the same datum in two
databases can be recognised and not counted as a contradiction."""
    n = _LEADING_NUM.search(str(value))
    if not n:
        return None
    try:
        return (measure.upper(), str(value).strip().startswith(">"),
                round(float(n.group(1)), 3))
    except ValueError:
        return None


# ===========================================================================
# Assertion builders — one per source
# ===========================================================================

def assertions_dbaasp() -> dict[str, list[Assertion]]:
    """DBAASP: every measurement row is an organism-resolved assertion."""
    path = RAW / "dbaasp" / "peptides_detail.jsonl"
    out: dict[str, list[Assertion]] = defaultdict(list)
    if not path.exists():
        return out

    n = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            n += 1

            seqs = []
            if rec.get("sequence"):
                seqs.append(str(rec["sequence"]).strip())
            for mono in rec.get("monomers") or []:
                if mono.get("sequence"):
                    seqs.append(str(mono["sequence"]).strip())
            seqs = [s for s in seqs if s]
            if not seqs:
                continue

            acc = rec.get("dbaaspId") or rec.get("id")
            # `reference` on an activity row is a 1-based index into articles[].
            articles = rec.get("articles") or []
            art_pmids = []
            for art in articles:
                pm = (art.get("pubmed") or {}).get("pubmedId")
                art_pmids.append(str(pm).strip() if pm else None)

            def pmids_for(ref):
                try:
                    idx = int(str(ref).strip()) - 1
                except (TypeError, ValueError):
                    return frozenset()
                if 0 <= idx < len(art_pmids) and art_pmids[idx]:
                    return frozenset({art_pmids[idx]})
                return frozenset()

            all_pmids = frozenset(p for p in art_pmids if p)
            rows: list[Assertion] = []

            for a in rec.get("targetActivities") or []:
                species = (a.get("targetSpecies") or {}).get("name")
                axis = target_axis(species)
                if axis in {"mammalian", "unknown"}:
                    continue
                measure = (a.get("activityMeasureGroup") or {}).get("name")
                unit = (a.get("unit") or {}).get("name")
                if axis == "antibacterial" and measure not in BACTERIAL_MEASURES:
                    # ref-3 (off by default, so ref-2 is unchanged): an NA-
                    # concentration "Not active" row has no measure group and
                    # was dropped on antibacterial only; it counts on every
                    # other class.
                    if not (os.environ.get("AMP_NOTE_ROWS") == "include" and measure is None
                            and activity_state(a.get("concentration"), a.get("note"), unit)
                            == "negative"):
                        continue
                st = activity_state(a.get("concentration"), a.get("note"), unit)
                if st is None:
                    continue
                rows.append(Assertion(
                    "dbaasp", axis, st, normalise(species),
                    f"{acc}: {measure or '?'} {a.get('concentration')} "
                    f"{unit or ''} vs {species}",
                    grade="measurement",
                    measurement=measurement_key(measure or "?", a.get("concentration")),
                    pmids=pmids_for(a.get("reference")) or all_pmids,
                ))

            for h in rec.get("hemoliticCytotoxicActivities") or []:
                cell = (h.get("targetCell") or {}).get("name")
                if not cell or not ERYTHROCYTE.search(cell):
                    continue
                st = hemolysis_state(h)
                if st is None:
                    continue
                rows.append(Assertion(
                    "dbaasp", "hemolytic", st, normalise(cell),
                    f"{acc}: {h.get('activityMeasureForLysisValue')} "
                    f"at {h.get('concentration')} on {cell}",
                ))

            if rec.get("antibiofilmActivities"):
                rows.append(Assertion("dbaasp", "antibiofilm", "positive",
                                      UNKNOWN_ORG, f"{acc}: antibiofilm record"))

            for s in seqs:
                out[s].extend(rows)
    log.info("dbaasp: %d records -> %d sequences with assertions", n, len(out))
    return out


def _read_fasta_seqs(path: Path) -> list[str]:
    seqs, buf = [], []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if buf:
                    seqs.append("".join(buf))
                buf = []
            elif line:
                buf.append(line.strip())
    if buf:
        seqs.append("".join(buf))
    return seqs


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


def assertions_dbamp() -> dict[str, list[Assertion]]:
    """dbAMP: three grades of evidence, kept strictly distinct.

      membership   activity-FASTA membership. Asserts the activity, names no
                   organism, carries no measurement. Positive-only.
      listing      the bulk `Targets` column names an organism but gives no value.
      measurement  `Targets` carries an inline value, e.g. "(MIC=>64ug/ml)".

    The third grade matters and overturns the earlier claim that dbAMP cannot
    express a negative: 20.3% of its measured target entries are ">X", i.e.
    assertions of NO inhibition. But they are not independent evidence — 99.1%
    of dbAMP measurements on sequences shared with DBAASP appear there verbatim.
    dbAMP mirrors DBAASP rather than curating separately, so the measurement
    tuple is recorded and the conflict typer refuses to count one datum twice.
    """
    base = RAW / "dbamp"
    out: dict[str, list[Assertion]] = defaultdict(list)

    for fname, activity in ACTIVITY_FILE_MAP.items():
        p = base / "activity" / fname
        if not p.exists():
            continue
        for seq in _read_fasta_seqs(p):
            if seq:
                out[seq].append(Assertion("dbamp", activity, "positive", UNKNOWN_ORG,
                                          f"member of {fname}", grade="membership"))

    zip_path = base / "dbAMP2024.zip"
    if zip_path.exists():
        with zipfile.ZipFile(zip_path) as zf:
            data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
        wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        i_seq, i_tgt, i_id = (header.index("Seq"), header.index("Targets"),
                              header.index("dbAMP_ID"))
        for row in it:
            seq = row[i_seq]
            if not seq:
                continue
            seq = str(seq).strip()
            out.setdefault(seq, [])
            if not row[i_tgt]:
                continue
            segments = [p for seg in str(row[i_tgt]).split("&&")
                        for p in (split_dbamp_segment(seg)
                                  if os.environ.get("AMP_DBAMP_SPLIT") == "include" else [seg])]
            for part in segments:
                if not part.strip():
                    continue
                org = normalise(strip_segment_header(part)
                                if os.environ.get("AMP_DBAMP_SPLIT") == "include" else part)
                axis = target_axis(part)
                if axis in {"mammalian", "unknown"}:
                    continue
                measure, value, unit = parse_dbamp_measurement(part)
                if measure is None:
                    out[seq].append(Assertion(
                        "dbamp", axis, "positive", org,
                        f"{row[i_id]}: Targets = {part.strip()[:70]}",
                        grade="listing"))
                    continue
                st = activity_state(value, None, unit)
                if st is None:
                    continue
                out[seq].append(Assertion(
                    "dbamp", axis, st, org,
                    f"{row[i_id]}: Targets = {part.strip()[:70]}",
                    grade="measurement",
                    measurement=measurement_key(measure, value)))
        wb.close()
    log.info("dbamp: %d sequences with assertions", len(out))
    return out


def assertions_dramp() -> dict[str, list[Assertion]]:
    """DRAMP: primary stratum only (general + clinical); patent kept separate."""
    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx",
             "patent": "patent_amps.xlsx"}
    out: dict[str, list[Assertion]] = defaultdict(list)

    for stratum in cfg["primary"]:
        path = RAW / "dramp" / files[stratum]
        if not path.exists():
            continue
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))

        def col(name):
            return header.index(name) if name in header else None

        i_seq, i_act = col("Sequence"), col("Activity")
        i_org, i_hem = col("Target_Organism"), col("Hemolytic_activity")
        i_id, i_pmid = col("DRAMP_ID"), col("Pubmed_ID")

        for row in it:
            seq = row[i_seq] if i_seq is not None else None
            if not seq:
                continue
            seq = str(seq).strip()
            if not seq:
                continue
            acc = row[i_id] if i_id is not None else "?"
            pmids = frozenset(re.findall(r"\d{6,9}", str(row[i_pmid])))                 if i_pmid is not None and row[i_pmid] else frozenset()
            orgs = extract_all(row[i_org]) if i_org is not None else []
            if not orgs:
                orgs = [UNKNOWN_ORG]

            text = str(row[i_act]) if i_act is not None and row[i_act] else ""

            def add(activity: str, state: str):
                for org in orgs:
                    out[seq].append(Assertion(
                        "dramp", activity, state, org,
                        f"{acc}: Activity = {text[:60]}",
                        grade="listing",
                        pmids=pmids,
                    ))

            # Shared, config-driven vocabulary — see src/conflict/dramp_terms.py.
            # Only asserted states become assertions; `unlabelled` is silence
            # and must not enter the conflict table.
            for axis, state in dramp_activity_states(text).items():
                if state in {"positive", "negative"}:
                    add(axis, state)

            if i_hem is not None:
                st = dramp_hemolysis_state(row[i_hem])
                if st in {"positive", "negative"}:
                    # hemolysis is measured on erythrocytes, not a microbe
                    out[seq].append(Assertion("dramp", "hemolytic", st, UNKNOWN_ORG,
                                              f"{acc}: {str(row[i_hem])[:60]}"))
        wb.close()
    log.info("dramp: %d sequences with assertions (strata=%s)", len(out), cfg["primary"])
    return out


# ===========================================================================
# Typing
# ===========================================================================

def type_conflicts(sources: dict[str, dict[str, list[Assertion]]]) -> list[TypedConflict]:
    """Classify every cross-source strict conflict as Type A, B or U.

    Parameterised over source names — nothing here knows what DBAASP is.
    """
    index: dict[str, dict[str, list[Assertion]]] = defaultdict(dict)
    for db, per_seq in sources.items():
        for seq, asserts in per_seq.items():
            if asserts:
                index[seq][db] = asserts

    # Every measurement each source holds for each sequence, regardless of the
    # state it implies. Used to recognise shared data rather than disagreement.
    all_keys: dict[str, dict[str, frozenset]] = {}
    for seq, per_db in index.items():
        all_keys[seq] = {
            db: frozenset(a.measurement for a in rows if a.measurement)
            for db, rows in per_db.items()
        }

    results: list[TypedConflict] = []
    duplicate_suppressed: Counter = Counter()
    for seq, per_db in index.items():
        if len(per_db) < 2:
            continue
        for db_a, db_b in combinations(sorted(per_db), 2):
            activities = ({a.activity for a in per_db[db_a]}
                          & {a.activity for a in per_db[db_b]})
            for act in activities:
                a_rows = [x for x in per_db[db_a] if x.activity == act]
                b_rows = [x for x in per_db[db_b] if x.activity == act]
                for pos_db, pos_rows, neg_db, neg_rows in (
                    (db_a, a_rows, db_b, b_rows),
                    (db_b, b_rows, db_a, a_rows),
                ):
                    pos = [x for x in pos_rows if x.state == "positive"]
                    neg = [x for x in neg_rows if x.state == "negative"]
                    if not pos or not neg:
                        continue

                    # Two databases holding the SAME measurement are not two
                    # sources disagreeing — they are one datum copied. dbAMP
                    # mirrors 99.1% of DBAASP measurements verbatim.
                    #
                    # The check is against the OTHER database's complete
                    # measurement set for this sequence, not just the opposing
                    # rows: if DBAASP records both "MIC 4" and "MIC >64" from
                    # two papers and dbAMP copied only the ">64", the two
                    # databases do not disagree — DBAASP holds that datum too.
                    # That is an intra-database disagreement wearing a
                    # cross-database costume, and it must not be counted here.
                    neg_all = all_keys[seq].get(neg_db, frozenset())
                    pos_all = all_keys[seq].get(pos_db, frozenset())
                    pos = [x for x in pos
                           if x.measurement is None or x.measurement not in neg_all]
                    neg = [x for x in neg
                           if x.measurement is None or x.measurement not in pos_all]
                    if not pos or not neg:
                        duplicate_suppressed[f"{pos_db}|{neg_db}|{act}"] += 1
                        continue

                    matched = ""
                    matched_pair: list[str] = []
                    neg_measurement = None
                    pos_pmids: frozenset = frozenset()
                    neg_pmids: frozenset = frozenset()
                    for p in pos:
                        for nrow in neg:
                            if same_organism(p.organism, nrow.organism):
                                matched = p.organism.canonical
                                # Record the rows that actually matched. Showing
                                # the first two assertions instead made Type A
                                # impossible to verify by eye.
                                matched_pair = [f"POS {p.evidence}",
                                                f"NEG {nrow.evidence}"]
                                neg_measurement = nrow.measurement
                                pos_pmids, neg_pmids = p.pmids, nrow.pmids
                                break
                        if matched:
                            break

                    pos_orgs = sorted({p.organism.canonical for p in pos
                                       if p.organism.matchable})
                    neg_orgs = sorted({x.organism.canonical for x in neg
                                       if x.organism.matchable})

                    if matched:
                        kind = "A_same_organism"
                    elif pos_orgs and neg_orgs:
                        kind = "B_different_organism"
                    else:
                        kind = "U_undetermined"

                    results.append(TypedConflict(
                        sequence=seq, activity=act, kind=kind,
                        positive_db=pos_db, negative_db=neg_db,
                        matched_organism=matched,
                        negative_measurement=neg_measurement,
                        positive_pmids=sorted(pos_pmids),
                        negative_pmids=sorted(neg_pmids),
                        shared_pmid=bool(pos_pmids & neg_pmids),
                        positive_organisms=pos_orgs[:8],
                        negative_organisms=neg_orgs[:8],
                        evidence=matched_pair or ([f"POS {p.evidence}" for p in pos[:2]]
                                                  + [f"NEG {x.evidence}" for x in neg[:2]]),
                    ))
    log.info("suppressed %d (source, activity) comparisons where the positive and "
             "negative were the same measurement copied between databases",
             sum(duplicate_suppressed.values()))
    return results


def main() -> None:
    require_fixed_map(__name__)
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")

    sources = {
        "dramp": assertions_dramp(),
        "dbamp": assertions_dbamp(),
        "dbaasp": assertions_dbaasp(),
    }

    all_seqs: set[str] = set()
    for per_seq in sources.values():
        all_seqs |= set(per_seq)
    shared = sum(1 for s in all_seqs
                 if sum(1 for d in sources if sources[d].get(s)) >= 2)

    conflicts = type_conflicts(sources)

    # A contradiction is a claim-versus-evidence pair, not a database pair. The
    # same DBAASP measurement reached once directly and once through dbAMP's
    # mirror of it is ONE contradiction, not two. Counting per database pair
    # double-counts every mirrored datum.
    def identity(c):
        return (c.sequence, c.activity, c.matched_organism, c.negative_measurement)

    distinct: dict = {}
    for c in conflicts:
        distinct.setdefault(identity(c), c)
    distinct_conflicts = list(distinct.values())
    print()
    print(f"  conflict instances (per source pair): {len(conflicts):,}")
    print(f"  distinct contradictions (deduped)   : {len(distinct_conflicts):,}")
    conflicts = distinct_conflicts

    by_kind = Counter(c.kind for c in conflicts)
    by_kind_activity = defaultdict(Counter)
    by_kind_pair = defaultdict(Counter)
    for c in conflicts:
        by_kind_activity[c.kind][c.activity] += 1
        by_kind_pair[c.kind][f"{c.positive_db}(+) vs {c.negative_db}(-)"] += 1

    seqs_by_kind = {k: len({c.sequence for c in conflicts if c.kind == k})
                    for k in by_kind}

    print("\n" + "=" * 78)
    print("TASK 3 — TYPED CONFLICTS (A / B / U)")
    print("=" * 78)
    print(f"\n  distinct sequences               : {len(all_seqs):,}")
    print(f"  sequences in >=2 sources         : {shared:,}")
    print(f"  conflict assertions (typed)      : {len(conflicts):,}\n")

    labels = {
        "A_same_organism": "Type A  same peptide, SAME organism    (contradiction)",
        "B_different_organism": "Type B  same peptide, DIFF organisms   (selectivity)",
        "U_undetermined": "Type U  organism unresolvable          (undetermined)",
    }
    for kind in ("A_same_organism", "B_different_organism", "U_undetermined"):
        n = by_kind.get(kind, 0)
        nseq = seqs_by_kind.get(kind, 0)
        rate = nseq / shared * 100 if shared else 0.0
        print(f"  {labels[kind]}")
        print(f"      conflicts {n:>6,}   distinct sequences {nseq:>6,}   "
              f"rate {rate:6.3f}% of shared")
        for act, c in by_kind_activity[kind].most_common(6):
            print(f"        {act:<16} {c:,}")
        for pair, c in by_kind_pair[kind].most_common(4):
            print(f"        {pair:<28} {c:,}")
        print()

    # ---- CHECK 2: provenance split on Type A -------------------------------
    # Same source paper on both sides means the two databases transcribed one
    # experiment differently — a curation error, and unarguable. Different
    # papers leaves room for genuine assay-condition differences.
    type_a = [c for c in conflicts if c.kind == "A_same_organism"]
    both_cited = [c for c in type_a if c.positive_pmids and c.negative_pmids]
    same_paper = [c for c in both_cited if c.shared_pmid]
    diff_paper = [c for c in both_cited if not c.shared_pmid]
    uncited = [c for c in type_a if not (c.positive_pmids and c.negative_pmids)]

    print("-" * 78)
    print("  CHECK 2 — provenance of Type A contradictions")
    print()
    print(f"    Type A total                        : {len(type_a):,}")
    print(f"    both sides cite a PubMed ID         : {len(both_cited):,}")
    print(f"      SAME paper  (transcription error) : {len(same_paper):,}"
          f"   {len(same_paper)/max(len(both_cited),1)*100:5.1f}% of cited")
    print(f"      DIFFERENT papers (conditions?)    : {len(diff_paper):,}"
          f"   {len(diff_paper)/max(len(both_cited),1)*100:5.1f}% of cited")
    print(f"    at least one side uncited           : {len(uncited):,}")
    print()
    if same_paper:
        print("    examples where both sides cite the same paper:")
        for c in same_paper[:5]:
            print(f"      PMID {','.join(c.positive_pmids & set(c.negative_pmids)) if False else ','.join(sorted(set(c.positive_pmids) & set(c.negative_pmids)))}"
                  f"  [{c.activity}] {c.matched_organism}")
            for e in c.evidence[:2]:
                print(f"        {e[:96]}")
    print()

    report_provenance = {
        "type_a_total": len(type_a),
        "both_sides_cited": len(both_cited),
        "same_paper": len(same_paper),
        "different_papers": len(diff_paper),
        "at_least_one_uncited": len(uncited),
        "same_paper_pct_of_cited": len(same_paper) / max(len(both_cited), 1) * 100,
        "examples_same_paper": [
            {"sequence": c.sequence, "activity": c.activity,
             "organism": c.matched_organism,
             "shared_pmids": sorted(set(c.positive_pmids) & set(c.negative_pmids)),
             "evidence": c.evidence}
            for c in same_paper[:25]
        ],
        "examples_different_papers": [
            {"sequence": c.sequence, "activity": c.activity,
             "organism": c.matched_organism,
             "positive_pmids": c.positive_pmids, "negative_pmids": c.negative_pmids,
             "evidence": c.evidence}
            for c in diff_paper[:25]
        ],
    }

    print("  NOTE: no pooled rate is reported. Type A and Type B are different")
    print("        phenomena and combining them would be misleading (config:")
    print("        conflict_typing.report_pooled_rate = false).")

    report = {
        "sequences_total": len(all_seqs),
        "sequences_in_2plus_sources": shared,
        "typed_conflicts_total": len(conflicts),
        "by_kind": dict(by_kind),
        "distinct_sequences_by_kind": seqs_by_kind,
        "rates_pct_of_shared": {
            k: (seqs_by_kind.get(k, 0) / shared * 100 if shared else 0.0)
            for k in labels
        },
        "by_kind_activity": {k: dict(v) for k, v in by_kind_activity.items()},
        "by_kind_db_pair": {k: dict(v) for k, v in by_kind_pair.items()},
        "provenance_type_a": report_provenance,
        "examples": {
            k: [
                {
                    "sequence": c.sequence, "activity": c.activity,
                    "positive_db": c.positive_db, "negative_db": c.negative_db,
                    "matched_organism": c.matched_organism,
                    "positive_organisms": c.positive_organisms,
                    "negative_organisms": c.negative_organisms,
                    "evidence": c.evidence,
                }
                for c in [x for x in conflicts if x.kind == k][:12]
            ]
            for k in labels
        },
    }
    out_path = OUT / "typed_conflicts.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(stamped(report), fh, indent=2, ensure_ascii=False)
    print(f"\n  full report -> {out_path.relative_to(REPO_ROOT)}")

    detail = RAW / "dbaasp" / "peptides_detail.jsonl"
    if detail.exists():
        n = sum(1 for _ in open(detail, encoding="utf-8"))
        if n < 25069:
            print(f"\n  ** DBAASP detail pull incomplete ({n:,}/25,069). "
                  "Numbers are provisional. **")


if __name__ == "__main__":
    main()
