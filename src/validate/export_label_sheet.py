"""Export the blind DRAMP sample as a CSV for a human to label.

Contains raw record text and two empty label columns. It deliberately does NOT
contain the parser's verdict or the agent's second-opinion labels — seeing
either before deciding makes agreement the path of least resistance, and the
resulting score would measure nothing.

Written as UTF-8 with BOM so Excel opens the Greek mu in "50 μM" correctly
rather than as mojibake.

Run:  .venv\\Scripts\\python.exe -m src.validate.export_label_sheet
Then fill label_antibacterial and label_hemolytic, save, and run score_dramp.
"""

from __future__ import annotations

import csv
import json

from ..utils.config import REPO_ROOT, resolve_path

LOGS = resolve_path("logs")

COLUMNS = [
    "idx",
    "dramp_id",
    "label_antibacterial",     # positive | negative | unlabelled
    "label_hemolytic",         # positive | negative | unlabelled
    "label_cytotoxic",         # positive | negative | unlabelled
    "note",
    "activity_raw",
    "hemolytic_raw",
    "cytotoxicity_raw",
    "target_organism_raw",
    "sequence",
]

GUIDANCE = [
    "# DRAMP parser validation - label sheet",
    "# Fill label_antibacterial, label_hemolytic and label_cytotoxic for every row.",
    "# Allowed values: positive | negative | unlabelled",
    "#",
    "#   positive   = DRAMP asserts the activity",
    "#   negative   = DRAMP asserts the activity is ABSENT",
    "#   unlabelled = DRAMP says nothing, or only that no information was found",
    "#",
    "# The distinction that matters most: 'No hemolysis information found in the",
    "# reference' means nobody looked -> unlabelled. 'No hemolytic activity was",
    "# detected' means somebody looked and found none -> negative.",
    "#",
    "# ---------------------------------------------------------------------",
    "# PINNED DEFINITIONS (config amp-discord-ref-1, tag config/ref-1)",
    "#",
    "# These are the definitions the parser is being tested against. They are",
    "# stated so that a disagreement means the parser MISREAD the record,",
    "# rather than that we drew the line in different places. The parser's",
    "# verdict on any individual row is NOT shown.",
    "#",
    "# ANTIBACTERIAL",
    "#   A bare 'Antimicrobial' term with no explicit antibacterial or",
    "#   anti-Gram term COUNTS as positive under the configured (broad)",
    "#   reading. So 'Antimicrobial, Anticancer' is positive.",
    "#   If you disagree with that reading, label what you think is right and",
    "#   say so in `note` - those rows are reported as a definitional",
    "#   divergence, not as parser error.",
    "#",
    "# HEMOLYTIC - threshold 50% lysis",
    "#   positive : reaches >=50% lysis at some tested dose, or quotes a bare",
    "#              numeric potency (HC50, MHC, LC50, HD50, EC50)",
    "#   negative : denies hemolysis; or peaks BELOW 50%; or gives a '>X' or",
    "#              '>=X' bound, meaning the endpoint was never reached;",
    "#              or 0% lysis",
    "#   A sub-threshold endpoint (HC10, MHC10) is NEGATIVE, for consistency",
    "#   with how an explicit '10% hemolysis' reading is treated.",
    "#",
    "# CYTOTOXIC - threshold 50% cell death",
    "#   VIABILITY IS INVERTED: 'cell viability 93.7%' means the cells lived,",
    "#   so that is NEGATIVE. positive needs viability <= 50%.",
    "#   'cell death rate 3%' is likewise NEGATIVE.",
    "#   'viability decreased by 5%' is a LOSS of 5%, i.e. 95% viability,",
    "#   so also NEGATIVE.",
    "#   positive : a measured 50% endpoint (IC50, CC50, LC50 = a number),",
    "#              or >=50% death, or viability <= 50%",
    "#   negative : explicit denial; a bounded endpoint (CC50 > 200 nM);",
    "#              death below 50%; viability above 50%; 'not active up to X'",
    "#   A sub-threshold endpoint (IC10, CC10) alone is NEGATIVE, same rule as",
    "#   hemolysis.",
    "# ---------------------------------------------------------------------",
    "#",
    "# Record anything that felt like a close call in `note`. Leave it blank",
    "# otherwise.",
]


ORIGINAL_STRATA = {
    "antibacterial_positive", "antibacterial_negative", "antibacterial_unlabelled",
    "hemolytic_negative", "hemolytic_positive",
}


def write_sheet(path, records, columns, guidance, start_idx_map):
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        for line in guidance:
            fh.write(line + chr(10))
        writer = csv.DictWriter(fh, fieldnames=columns, quoting=csv.QUOTE_ALL)
        writer.writeheader()
        for rec in records:
            row = {c: "" for c in columns}
            row["idx"] = start_idx_map[rec["dramp_id"]]
            row["dramp_id"] = rec["dramp_id"]
            for c in ("activity_raw", "hemolytic_raw", "cytotoxicity_raw",
                      "target_organism_raw", "sequence"):
                if c in columns:
                    row[c] = rec[c]
            writer.writerow(row)
    return len(records)


def main() -> None:
    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    records = blank["records"]
    # Stable row numbers: idx is assigned over the FULL 136-record sample, so a
    # row keeps the same number whichever sheet it appears in. Scoring keys on
    # dramp_id regardless, but matching numbers make the sheets comparable by eye.
    idx_map = {r["dramp_id"]: i for i, r in enumerate(records, start=1)}

    topup = [r for r in records if r.get("membership") == "new_only"]
    rest = [r for r in records if r.get("membership") != "new_only"]
    new35 = [r for r in rest if r["sample_stratum"] not in ORIGINAL_STRATA]
    orig101 = [r for r in rest if r["sample_stratum"] in ORIGINAL_STRATA]

    topup_note = [
        "#",
        f"# TOP-UP BLOCK ({len(topup)} records) is appended at the end of this",
        "# sheet, after the main block. Those records were drawn from the part",
        "# of the hemolytic-negative and cytotoxic-negative strata that did not",
        "# exist when the original sample was taken, so they are enriched for",
        "# the cases the previous rules mishandled: '>X' bounds, sub-threshold",
        "# endpoints, parenthetical glosses. Label them the same way; they are",
        "# scored as a separate block so precision can be reported on the",
        "# original records, on these, and as a weighted combination.",
    ] if topup else []

    # Sheet A: records added after the first 101, plus the top-up block.
    n_a = write_sheet(
        LOGS / "dramp_label_sheet_new35.csv", new35 + topup, COLUMNS,
        GUIDANCE + [
            "#",
            f"# Main block: {len(new35)} records added after the first 101,",
            "# drawn from the cytotoxic strata. All three axes need labelling.",
        ] + topup_note, idx_map)

    # Sheet B: cytotoxic only, for the records already labelled on two axes.
    cyto_cols = ["idx", "dramp_id", "label_cytotoxic", "note",
                 "cytotoxicity_raw", "activity_raw", "sequence"]
    n_b = write_sheet(
        LOGS / "dramp_label_sheet_cytotoxic101.csv", orig101, cyto_cols,
        [
            "# DRAMP parser validation - cytotoxic axis only",
            f"# The {len(orig101)} records already labelled for antibacterial and",
            "# hemolytic. Only label_cytotoxic is needed here.",
            "# Allowed values: positive | negative | unlabelled",
            "#",
            "#   positive   = DRAMP asserts cytotoxicity",
            "#   negative   = DRAMP asserts cytotoxicity is ABSENT",
            "#   unlabelled = DRAMP says nothing, or only that no information was found",
            "#",
            "# Cytotoxicity is usually a viability or death-rate percentage against a",
            "# named cell line. Judge from the number, not from the field being",
            "# populated: 'cell viability 93.7%' is NOT cytotoxic, and 'cell death",
            "# rate 3%' is not either.",
            "#",
            "# activity_raw is included for context only; do not label it here.",
        ], idx_map)

    print(f"wrote {n_a} rows -> logs/dramp_label_sheet_new35.csv  (3 axes"
          f"{f'; {len(topup)} of them the top-up block' if topup else ''})")
    print(f"wrote {n_b} rows -> logs/dramp_label_sheet_cytotoxic101.csv  (cytotoxic only)")
    print("no parser verdicts and no agent labels are present in either file")

    path = LOGS / "dramp_label_sheet.csv"
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        for line in GUIDANCE + topup_note:
            fh.write(line + chr(10))
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, quoting=csv.QUOTE_ALL)
        writer.writeheader()
        for rec in records:
            writer.writerow({
                "idx": idx_map[rec["dramp_id"]],
                "dramp_id": rec["dramp_id"],
                "label_antibacterial": "",
                "label_hemolytic": "",
                "label_cytotoxic": "",
                "note": "",
                "activity_raw": rec["activity_raw"],
                "hemolytic_raw": rec["hemolytic_raw"],
                "cytotoxicity_raw": rec["cytotoxicity_raw"],
                "target_organism_raw": rec["target_organism_raw"],
                "sequence": rec["sequence"],
            })

    print(f"wrote {len(records)} unlabelled rows -> {path.relative_to(REPO_ROOT)}")
    print("no parser verdicts and no agent labels are present in this file")


if __name__ == "__main__":
    main()
