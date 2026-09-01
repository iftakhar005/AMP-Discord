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
    "# DRAMP parser validation — label sheet",
    "# Fill label_antibacterial, label_hemolytic and label_cytotoxic for every row.",
    "# Allowed values: positive | negative | unlabelled",
    "#",
    "#   positive   = DRAMP asserts the activity",
    "#   negative   = DRAMP asserts the activity is ABSENT",
    "#   unlabelled = DRAMP says nothing, or only says no information was found",
    "#",
    "# The distinction that matters most: 'No hemolysis information found in the",
    "# reference' means nobody looked -> unlabelled. 'No hemolytic activity was",
    "# detected' means somebody looked and found none -> negative.",
    "#",
    "# Where a percentage or potency value is given, use your own judgement about",
    "# what counts as active and record it in `note` if the call was close.",
    "# Leave `note` blank otherwise.",
    "#",
    "# Cytotoxicity is usually a viability or death-rate percentage against a",
    "# named cell line. Judge from the number: 'cell viability 93.7%' is not",
    "# cytotoxic even though the field is populated.",
]


def main() -> None:
    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    records = blank["records"]

    path = LOGS / "dramp_label_sheet.csv"
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        for line in GUIDANCE:
            fh.write(line + "\n")
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, quoting=csv.QUOTE_ALL)
        writer.writeheader()
        for i, rec in enumerate(records, start=1):
            writer.writerow({
                "idx": i,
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
