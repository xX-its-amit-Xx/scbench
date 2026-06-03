# SPDX-License-Identifier: GPL-3.0-or-later
import numpy as np

from scbench import io
from scbench.registry import Dataset


def test_md5_and_verify(tmp_path):
    p = tmp_path / "f.bin"
    p.write_bytes(b"hello scbench")
    digest = io.md5sum(p)
    assert len(digest) == 32
    assert io.verify_md5(p, digest)
    assert not io.verify_md5(p, "0" * 32)
    # empty expected -> skipped (returns True with a warning)
    assert io.verify_md5(p, "")


def test_json_roundtrip_with_numpy(tmp_path):
    p = tmp_path / "x.json"
    obj = {"a": np.int64(3), "b": np.float32(1.5), "c": [1, 2], "d": np.array([1, 2])}
    io.write_json(obj, p)
    back = io.read_json(p)
    assert back["a"] == 3
    assert abs(back["b"] - 1.5) < 1e-6
    assert back["d"] == [1, 2]


def test_path_helpers():
    assert io.preprocessed_path("out", "ds").as_posix().endswith("out/ds/preprocessed.h5ad")
    assert io.integrated_path("out", "ds", "m").as_posix().endswith("out/ds/m/integrated.h5ad")
    assert io.metrics_path("out", "ds", "m").as_posix().endswith("out/ds/m/metrics.json")


def test_fetch_dataset_uses_local_file(tmp_path):
    # A dataset with no url but a present local file and empty md5 -> returned as-is.
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    f = data_dir / "local.h5ad"
    f.write_bytes(b"not really h5ad but exists")
    ds = Dataset(name="local", url="", md5="", batch_key="b", label_key="l",
                 filename="local.h5ad")
    out = io.fetch_dataset(ds, data_dir)
    assert out == f
