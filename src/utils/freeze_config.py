"""Verify the configuration hash against the reference block (the tool config.yaml's header names).

    .venv\\Scripts\\python.exe -m src.utils.freeze_config --verify

Prints the live hash of config.yaml (with the `sha256:` field blanked), the hash recorded in
`reference_configuration`, and whether they match. Exit status 1 on a mismatch. To freeze a new
reference, edit the block (id, frozen_on, git_tag, change_from_previous), run this without
`--verify` to print the hash, put it in `sha256:`, commit, then tag `git_tag`.
"""

from __future__ import annotations

import sys

from .config import load_config
from .provenance import config_sha256


def main() -> None:
    ref = load_config().get("reference_configuration") or {}
    live, recorded = config_sha256(), ref.get("sha256")
    print(f"id        {ref.get('id')}  frozen_on {ref.get('frozen_on')}  tag {ref.get('git_tag')}")
    print(f"live      {live}")
    print(f"recorded  {recorded}")
    ok = live == recorded
    print("MATCH" if ok else "MISMATCH")
    if "--verify" in sys.argv and not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
