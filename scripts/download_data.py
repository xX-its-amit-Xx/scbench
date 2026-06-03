# SPDX-License-Identifier: GPL-3.0-or-later
"""Download the benchmark datasets listed in a config and report their checksums.

Because we never ship fabricated MD5s, the intended workflow is:

  1. Leave ``md5: ""`` in configs/datasets.yaml (verification is skipped with a
     warning the first time).
  2. Run this script: it downloads each dataset and PRINTS the computed md5.
  3. Paste the printed md5 back into the config so subsequent runs verify.

Usage::

    python scripts/download_data.py                       # all datasets in datasets.yaml
    python scripts/download_data.py --dataset pancreas
    python scripts/download_data.py --config configs/full.yaml --data-dir data
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

# Allow running from a source checkout without installing.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from scbench import io  # noqa: E402
from scbench.config import load_config  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/datasets.yaml",
                    help="YAML with a `datasets:` list (default: configs/datasets.yaml)")
    ap.add_argument("--dataset", help="Only this dataset (default: all)")
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--force", action="store_true", help="Re-download even if cached")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    data_dir = Path(args.data_dir)
    any_done = False
    for ds in cfg.datasets:
        if args.dataset and ds.name != args.dataset:
            continue
        any_done = True
        if not ds.url:
            print(f"[skip] {ds.name}: no url set in {args.config} "
                  f"(provide a local file at {data_dir / ds.cache_filename} instead).")
            continue
        path = io.fetch_dataset(ds, data_dir, force=args.force)
        digest = io.md5sum(path)
        status = "matches config" if (ds.md5 and ds.md5.lower() == digest.lower()) else \
                 ("NO md5 in config — paste this in" if not ds.md5 else "MISMATCH vs config!")
        print(f"[ok]   {ds.name}: {path}")
        print(f"       md5 = {digest}   ({status})")
    if not any_done:
        print(f"No matching datasets in {args.config}.")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
