# SPDX-License-Identifier: GPL-3.0-or-later
"""Small logging + resource-measurement helpers shared across the package."""
from __future__ import annotations

import contextlib
import logging
import os
import time
from dataclasses import dataclass
from typing import Iterator, Optional

_CONFIGURED = False


def get_logger(name: str = "scbench") -> logging.Logger:
    global _CONFIGURED
    if not _CONFIGURED:
        level = os.environ.get("SCBENCH_LOGLEVEL", "INFO").upper()
        logging.basicConfig(
            level=level,
            format="%(asctime)s | %(levelname)-7s | %(name)s | %(message)s",
            datefmt="%H:%M:%S",
        )
        _CONFIGURED = True
    return logging.getLogger(name)


@dataclass
class ResourceUsage:
    runtime_s: float
    peak_mem_mb: float


def _peak_rss_mb() -> Optional[float]:
    """Best-effort peak resident set size in MB (None if unavailable)."""
    try:
        import resource  # Unix only

        # ru_maxrss is KB on Linux, bytes on macOS.
        maxrss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        import sys

        if sys.platform == "darwin":
            return maxrss / (1024 * 1024)
        return maxrss / 1024
    except Exception:
        pass
    try:
        import psutil  # cross-platform fallback

        return psutil.Process().memory_info().rss / (1024 * 1024)
    except Exception:
        return None


@contextlib.contextmanager
def measure(label: str = "") -> Iterator["ResourceBox"]:
    """Context manager that records wall-clock time and peak memory.

    Usage::

        with measure("harmony") as box:
            run(...)
        print(box.usage.runtime_s, box.usage.peak_mem_mb)
    """
    box = ResourceBox()
    start = time.perf_counter()
    try:
        yield box
    finally:
        runtime = time.perf_counter() - start
        peak = _peak_rss_mb()
        box.usage = ResourceUsage(runtime_s=runtime, peak_mem_mb=float(peak) if peak else float("nan"))
        if label:
            get_logger().info("%s finished in %.1fs (peak %.0f MB)", label, runtime, box.usage.peak_mem_mb)


class ResourceBox:
    usage: ResourceUsage = ResourceUsage(float("nan"), float("nan"))
