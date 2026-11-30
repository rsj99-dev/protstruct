# -*- coding: utf-8 -*-
"""Q8 模型元数据加载与一致性检查。"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict

from .alphabet import Q8_LABELS


def load_metadata(model_dir: str) -> dict:
    path = Path(model_dir) / "metadata.json"
    if not path.is_file():
        raise FileNotFoundError("Q8 model metadata not found: %s" % path)
    metadata = json.loads(path.read_text(encoding="utf-8"))
    if tuple(metadata.get("label_order", ())) != Q8_LABELS:
        raise ValueError("Q8 label order mismatch")
    if metadata.get("label_scheme") != "DSSP-8":
        raise ValueError("Unsupported Q8 label scheme")
    if metadata.get("prediction_mode") != "sequence_only_cpu":
        raise ValueError("Unsupported Q8 prediction mode")
    return metadata


def validate_feature_metadata(metadata: dict, extractor_metadata: dict) -> None:
    keys = ("radius", "window_size", "alphabet", "include_onehot", "include_properties", "include_stats", "include_dipeptides", "n_features")
    for key in keys:
        expected = metadata.get(key, False) if key == "include_dipeptides" else metadata.get(key)
        if expected != extractor_metadata.get(key):
            raise ValueError("Feature metadata mismatch: %s" % key)
    if metadata.get("feature_schema_version") == "2.0":
        for key in ("groups", "windows", "feature_config_sha256", "base_feature_config_sha256", "block_dimensions",
                    "full_n_features", "selected_feature_indices", "selection_ratio", "feature_names", "feature_sources"):
            if metadata.get(key) != extractor_metadata.get(key):
                raise ValueError("Feature metadata mismatch: %s" % key)


def validate_tiny_tcn_metadata(metadata: dict) -> None:
    expected = {"model": "q8_tiny_tcn", "model_type": "tiny_tcn", "model_version": "0.6.0",
                "input": "20-aa one-hot", "input_alphabet": "ACDEFGHIKLMNPQRSTVWY",
                "n_classes": 8, "n_blocks": 3, "hidden_channels": 64, "kernel_size": 5,
                "model_file": "model.bin"}
    for key, value in expected.items():
        if metadata.get(key) != value:
            raise ValueError("Tiny-TCN metadata mismatch: %s" % key)
    if metadata.get("dilations") != [1, 2, 4]:
        raise ValueError("Tiny-TCN metadata mismatch: dilations")


def model_summary(metadata: dict) -> Dict[str, object]:
    return {
        "model_version": metadata.get("model_version"),
        "model_type": metadata.get("model_type"),
        "label_scheme": metadata.get("label_scheme"),
        "n_features": metadata.get("n_features"),
        "radius": metadata.get("radius"),
        "model_name": metadata.get("model_name"),
        "framework": metadata.get("framework"),
    }
