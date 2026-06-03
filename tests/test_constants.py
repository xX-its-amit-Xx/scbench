# SPDX-License-Identifier: GPL-3.0-or-later
from scbench import constants as C


def test_results_columns_schema():
    for col in ["dataset", "method", "ecosystem", "metric", "value",
                "metric_group", "runtime_s", "peak_mem_mb", "status"]:
        assert col in C.RESULTS_COLUMNS


def test_overall_weights_sum_to_one():
    assert abs(C.BIO_WEIGHT + C.BATCH_WEIGHT - 1.0) < 1e-9


def test_standard_keys_are_distinct():
    keys = {C.EMB_KEY, C.PCA_KEY, C.UMAP_KEY, C.CLUSTER_KEY, C.PROVENANCE_KEY}
    assert len(keys) == 5
