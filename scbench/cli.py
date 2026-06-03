# SPDX-License-Identifier: GPL-3.0-or-later
"""``scbench`` command-line interface.

Thin argparse wrapper over :mod:`scbench.pipeline`. Each subcommand maps to one
pipeline stage so that Nextflow processes (and cookbook users) can run any stage
in isolation, and ``scbench run`` executes a whole config end-to-end.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

from . import __version__
from . import pipeline
from .config import Config, load_config
from .logging_utils import get_logger
from .registry import METHODS, METRICS, load_plugins

log = get_logger("scbench.cli")


def _add_config(p: argparse.ArgumentParser) -> None:
    p.add_argument("-c", "--config", required=True, help="Path to a benchmark YAML config.")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="scbench", description="Benchmark single-cell integration methods.")
    p.add_argument("--version", action="version", version=f"scbench {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    # list
    pl = sub.add_parser("list", help="List registered methods and metrics.")
    pl.add_argument("--what", choices=["methods", "metrics", "all"], default="all")

    # download
    pd_ = sub.add_parser("download", help="Download & checksum datasets.")
    _add_config(pd_)
    pd_.add_argument("--dataset", help="Only this dataset (default: all in config).")
    pd_.add_argument("--force", action="store_true", help="Re-download even if cached.")

    # preprocess
    pp = sub.add_parser("preprocess", help="Normalize/HVG/PCA a dataset.")
    _add_config(pp)
    pp.add_argument("--dataset", required=True)
    pp.add_argument("--input", help="Override raw input .h5ad path.")

    # run-method
    rm = sub.add_parser("run-method", help="Run one integration method on a preprocessed dataset.")
    _add_config(rm)
    rm.add_argument("--dataset", required=True)
    rm.add_argument("--method", required=True)
    rm.add_argument("--input", help="Override preprocessed .h5ad path.")

    # run-metrics
    rs = sub.add_parser("run-metrics", help="Score one integrated result.")
    _add_config(rs)
    rs.add_argument("--dataset", required=True)
    rs.add_argument("--method", required=True)
    rs.add_argument("--input", help="Override integrated .h5ad path.")

    # aggregate
    ag = sub.add_parser("aggregate", help="Collect metrics.json files into results.csv.")
    _add_config(ag)

    # report
    rp = sub.add_parser("report", help="Build plots + HTML report from results.csv.")
    _add_config(rp)

    # run (whole config)
    rn = sub.add_parser("run", help="Run the entire config end-to-end in-process.")
    _add_config(rn)
    rn.add_argument("--no-download", action="store_true", help="Assume datasets are already present.")

    return p


def _cfg(args) -> Config:
    return load_config(args.config)


def cmd_list(args) -> int:
    load_plugins()
    if args.what in ("methods", "all"):
        print("Methods:")
        for name, m in sorted(METHODS.items()):
            print(f"  {name:<14} [{m.ecosystem:<6}] {m.description}")
    if args.what in ("metrics", "all"):
        print("Metrics:")
        for name, m in sorted(METRICS.items()):
            print(f"  {name:<18} [{m.group}] {m.description}")
    return 0


def cmd_download(args) -> int:
    paths = pipeline.stage_download(_cfg(args), args.dataset, force=args.force)
    for pth in paths:
        print(pth)
    return 0


def cmd_preprocess(args) -> int:
    out = pipeline.stage_preprocess(_cfg(args), args.dataset, input_path=_opt(args.input))
    print(out)
    return 0


def cmd_run_method(args) -> int:
    out = pipeline.stage_integrate(_cfg(args), args.dataset, args.method, input_path=_opt(args.input))
    print(out)
    return 0


def cmd_run_metrics(args) -> int:
    out = pipeline.stage_score(_cfg(args), args.dataset, args.method, input_path=_opt(args.input))
    print(out)
    return 0


def cmd_aggregate(args) -> int:
    print(pipeline.stage_aggregate(_cfg(args)))
    return 0


def cmd_report(args) -> int:
    print(pipeline.stage_report(_cfg(args)))
    return 0


def cmd_run(args) -> int:
    out = pipeline.run_all(_cfg(args), download=not args.no_download)
    print(f"Report: {out}")
    return 0


_DISPATCH = {
    "list": cmd_list,
    "download": cmd_download,
    "preprocess": cmd_preprocess,
    "run-method": cmd_run_method,
    "run-metrics": cmd_run_metrics,
    "aggregate": cmd_aggregate,
    "report": cmd_report,
    "run": cmd_run,
}


def _opt(v: Optional[str]) -> Optional[Path]:
    return Path(v) if v else None


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv if argv is not None else sys.argv[1:])
    try:
        return _DISPATCH[args.command](args)
    except Exception as exc:  # surface a clean error, full traceback at DEBUG
        log.error("%s: %s", type(exc).__name__, exc)
        if get_logger().level <= 10:
            raise
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
