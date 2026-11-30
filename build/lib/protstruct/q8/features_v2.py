# -*- coding: utf-8 -*-
"""FASTA-only v2 多尺度、理化性质、BLOSUM62 与局部模式特征。"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

from .alphabet import (
    AA_ALPHABET, AA_TO_INDEX, ENCODING_ALPHABET, PAD_INDEX, UNKNOWN_INDEX, normalize_sequence,
)
from .features import DEFAULT_CONFIG, FeatureExtractor

DEFAULT_CONFIG_V2 = Path(__file__).with_name("feature_config_v2.json")
PROPERTY_INDEX = {"hydropathy": 0, "volume": 1, "polarity": 2, "charge": 3,
                  "aromatic": 4, "glycine": 5, "proline": 6}


def _config_hash(config: dict) -> str:
    payload = json.dumps(config, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _windows(values: np.ndarray, window_size: int, pad_value: float = 0) -> np.ndarray:
    padding = window_size // 2
    padded = np.pad(values, ((padding, padding),) + ((0, 0),) * (values.ndim - 1), mode="constant", constant_values=pad_value)
    return np.lib.stride_tricks.sliding_window_view(padded, window_size, axis=0)


class FullWindowBlock:
    """与旧 FeatureExtractor 等价的可向量化完整窗口块。"""

    def __init__(self, window_size: int, config: dict) -> None:
        if window_size < 1:
            raise ValueError("window_size 必须为正数")
        self.window_size = window_size
        self.left_context = window_size // 2
        self.right_context = window_size - self.left_context - 1
        self.config = config
        self.n_aa = len(ENCODING_ALPHABET)
        self.property_names = list(config["properties"])
        self.n_properties = len(self.property_names)
        self.property_table = np.zeros((self.n_aa, self.n_properties), dtype=np.float32)
        for aa, values in config["values"].items():
            self.property_table[AA_TO_INDEX[aa]] = np.asarray(values, dtype=np.float32)
        self.n_features = window_size * (self.n_aa + self.n_properties) + 16

    def feature_names(self) -> List[str]:
        names = []
        offsets = range(-self.left_context, self.right_context + 1)
        for offset in offsets:
            names.extend("aa_%+d_%s" % (offset, aa) for aa in ENCODING_ALPHABET)
        for offset in offsets:
            names.extend("prop_%+d_%s" % (offset, name) for name in self.property_names)
        for window in (3, 7):
            for name in ("hydrophobic", "positive", "negative", "glycine", "proline", "aromatic", "unknown"):
                names.append("stat_r%d_%s" % (window, name))
        names.extend(("n_terminal", "c_terminal"))
        return names

    def transform(self, sequence: str) -> np.ndarray:
        if not sequence:
            return np.empty((0, self.n_features), dtype=np.float32)
        encoded = np.asarray([AA_TO_INDEX[aa] for aa in sequence], dtype=np.int32)
        length = len(sequence)
        window_indices = _windows(encoded[:, None], self.window_size, pad_value=PAD_INDEX)[:, 0, :]
        onehot = np.zeros((length, self.window_size, self.n_aa), dtype=np.float32)
        onehot[np.arange(length)[:, None], np.arange(self.window_size)[None, :], window_indices] = 1.0
        properties = self.property_table[window_indices]
        stats = []
        for radius in (3, 7):
            width = 2 * radius + 1
            local_indices = _windows(encoded[:, None], width, pad_value=PAD_INDEX)[:, 0, :]
            valid = local_indices != PAD_INDEX
            denominator = valid.sum(axis=1).astype(np.float64)
            local_properties = self.property_table[local_indices]
            values = (
                (local_properties[:, :, PROPERTY_INDEX["hydropathy"]] > 0) & valid,
                (local_properties[:, :, PROPERTY_INDEX["charge"]] > 0) & valid,
                (local_properties[:, :, PROPERTY_INDEX["charge"]] < 0) & valid,
                (local_properties[:, :, PROPERTY_INDEX["glycine"]] > 0) & valid,
                (local_properties[:, :, PROPERTY_INDEX["proline"]] > 0) & valid,
                (local_properties[:, :, PROPERTY_INDEX["aromatic"]] > 0) & valid,
                (local_indices == UNKNOWN_INDEX) & valid,
            )
            for value in values:
                stats.append((value.sum(axis=1, dtype=np.float64) / denominator).astype(np.float32))
        positions = np.arange(length)
        stats.append((positions < 5).astype(np.float32))
        stats.append((positions >= length - 5).astype(np.float32))
        output = np.concatenate(
            [onehot.reshape(length, -1), properties.reshape(length, -1), np.stack(stats, axis=1)], axis=1
        ).astype(np.float32, copy=False)
        if not np.isfinite(output).all():
            raise ValueError("非有限窗口特征")
        return output


class MultiscaleFeatureExtractor:
    """在 751 维基线之上按预声明组追加 FASTA-only 特征。"""

    def __init__(
        self,
        groups: Optional[Sequence[str]] = None,
        windows: Optional[Sequence[int]] = None,
        config: Optional[dict] = None,
        config_path: Optional[Path] = None,
        base_config_path: Optional[Path] = None,
        selected_indices: Optional[Sequence[int]] = None,
    ) -> None:
        self.config_path = Path(config_path) if config_path else DEFAULT_CONFIG_V2
        self.config = config or json.loads(self.config_path.read_text(encoding="utf-8"))
        if self.config.get("alphabet") != ENCODING_ALPHABET:
            raise ValueError("v2 特征字母表不匹配")
        self.groups = list(groups or [])
        allowed_groups = {"multiscale", "physchem", "blosum62", "patterns"}
        if not set(self.groups) <= allowed_groups or len(set(self.groups)) != len(self.groups):
            raise ValueError("非法或重复特征组")
        self.windows = list(windows or [])
        if "multiscale" in self.groups and not self.windows:
            raise ValueError("multiscale 需要至少一个窗口")
        if any(window not in self.config["multiscale_windows"] for window in self.windows):
            raise ValueError("非法多尺度窗口")
        self.base_config_path = Path(base_config_path) if base_config_path else DEFAULT_CONFIG
        self.base_config = json.loads(self.base_config_path.read_text(encoding="utf-8"))
        self.base_extractor = FeatureExtractor(radius=10, config=self.base_config)
        self.base_block = FullWindowBlock(21, self.base_config)
        self.base_names = self.base_block.feature_names()
        self.blocks = [FullWindowBlock(window, self.base_config) for window in self.windows]
        self.base_property_table = np.zeros((len(ENCODING_ALPHABET), self.base_extractor.n_properties), dtype=np.float32)
        for aa, values in self.base_config["values"].items():
            self.base_property_table[AA_TO_INDEX[aa]] = np.asarray(values, dtype=np.float32)
        self.flexibility = np.asarray(
            [self.config["flexibility"]["values"][aa] for aa in ENCODING_ALPHABET], dtype=np.float32
        )
        order = self.config["blosum62"]["order"]
        matrix = np.asarray(self.config["blosum62"]["matrix"], dtype=np.float32)
        if matrix.shape != (20, 20) or not np.allclose(matrix, matrix.T):
            raise ValueError("BLOSUM62 矩阵必须为对称 20×20")
        self.blosum_table = np.zeros((len(ENCODING_ALPHABET), 20), dtype=np.float32)
        for row, aa in enumerate(order):
            self.blosum_table[AA_TO_INDEX[aa]] = matrix[row]
        self.n_features = self._feature_count()
        self.full_n_features = self.n_features
        self.selected_indices = None
        if selected_indices is not None:
            indices = np.asarray(selected_indices, dtype=np.int32)
            if indices.ndim != 1 or not len(indices) or len(set(indices.tolist())) != len(indices):
                raise ValueError("selected_indices 必须是非空唯一索引")
            if np.any(indices < 0) or np.any(indices >= self.full_n_features):
                raise ValueError("selected_indices 超出特征范围")
            self.selected_indices = indices
            self.n_features = len(indices)

    def _feature_count(self) -> int:
        count = self.base_extractor.n_features + sum(block.n_features for block in self.blocks)
        if "physchem" in self.groups:
            count += 21 + len(self.config["physchem_windows"]) * 4 * 4
        if "blosum62" in self.groups:
            count += 21 * 20
        if "patterns" in self.groups:
            count += len(self.config["pattern_windows"]) + len(self.config["fourier_windows"]) * len(self.config["fourier_periods"])
            count += len(self.config["gly_pro_windows"]) * 2
        return count

    def feature_names(self) -> List[str]:
        names = list(self.base_names)
        for window, block in zip(self.windows, self.blocks):
            names.extend("ms%d_%s" % (window, name) for name in block.feature_names())
        if "physchem" in self.groups:
            names.extend("physchem_flex_%+d" % offset for offset in range(-10, 11))
            for window in self.config["physchem_windows"]:
                for prop in ("hydropathy", "polarity", "charge", "flexibility"):
                    for stat in ("mean", "std", "min", "max"):
                        names.append("physchem_%s_%d_%s" % (prop, window, stat))
        if "blosum62" in self.groups:
            for offset in range(-10, 11):
                names.extend("blosum62_%+d_%s" % (offset, aa) for aa in self.config["blosum62"]["order"])
        if "patterns" in self.groups:
            names.extend("entropy_%d" % window for window in self.config["pattern_windows"])
            for window in self.config["fourier_windows"]:
                for period in self.config["fourier_periods"]:
                    names.append("hydropathy_fourier_%d_%.1f" % (window, period))
            for window in self.config["gly_pro_windows"]:
                names.extend(("gly_density_%d" % window, "pro_density_%d" % window))
        if self.selected_indices is not None:
            names = [names[index] for index in self.selected_indices]
        return names

    def _physchem(self, sequence: str, encoded: np.ndarray) -> np.ndarray:
        properties = self.base_property_table
        hydropathy = properties[:, PROPERTY_INDEX["hydropathy"]][encoded]
        polarity = properties[:, PROPERTY_INDEX["polarity"]][encoded]
        charge = properties[:, PROPERTY_INDEX["charge"]][encoded]
        flexibility = self.flexibility[encoded]
        table = np.stack([hydropathy, polarity, charge, flexibility], axis=1).astype(np.float32)
        values = [_windows(flexibility[:, None], 21)[:, 0, :].reshape(len(sequence), -1)]
        for window in self.config["physchem_windows"]:
            local = np.transpose(_windows(table, window), (0, 2, 1))
            valid = _windows(encoded[:, None], window, pad_value=PAD_INDEX)[:, 0, :] != PAD_INDEX
            denominator = valid.sum(axis=1).astype(np.float64)
            mean = (np.where(valid[:, :, None], local, 0).sum(axis=1, dtype=np.float64) / denominator[:, None]).astype(np.float32)
            centered = np.where(valid[:, :, None], local - mean[:, None, :], 0)
            std = np.sqrt((centered ** 2).sum(axis=1, dtype=np.float64) / denominator[:, None]).astype(np.float32)
            minimum = np.min(np.where(valid[:, :, None], local, np.inf), axis=1).astype(np.float32)
            maximum = np.max(np.where(valid[:, :, None], local, -np.inf), axis=1).astype(np.float32)
            for prop in range(4):
                for stat in (mean, std, minimum, maximum):
                    values.append(stat[:, prop:prop + 1])
        return np.concatenate(values, axis=1).astype(np.float32, copy=False)

    def _blosum(self, encoded: np.ndarray) -> np.ndarray:
        return self.blosum_table[_windows(encoded[:, None], 21, pad_value=PAD_INDEX)[:, 0, :]].reshape(len(encoded), -1).astype(np.float32, copy=False)

    def _patterns(self, sequence: str, encoded: np.ndarray) -> np.ndarray:
        length = len(sequence)
        positions = np.arange(length)
        hydropathy = self.base_property_table[encoded, PROPERTY_INDEX["hydropathy"]]
        values = []
        for window in self.config["pattern_windows"]:
            local = _windows(encoded[:, None], window, pad_value=PAD_INDEX)[:, 0, :]
            valid = local != PAD_INDEX
            counts = np.stack([(local == index).sum(axis=1) for index in range(len(ENCODING_ALPHABET) - 1)], axis=1)
            total = counts.sum(axis=1)
            probabilities = np.divide(counts, total[:, None], out=np.zeros_like(counts, dtype=np.float64), where=total[:, None] > 0)
            entropy = -np.sum(np.where(probabilities > 0, probabilities * np.log2(np.maximum(probabilities, 1e-300)), 0), axis=1)
            values.append(entropy.astype(np.float32))
        for window in self.config["fourier_windows"]:
            local_positions = _windows(positions[:, None], window)[:, 0, :]
            local_hydropathy = _windows(hydropathy[:, None], window)[:, 0, :]
            valid = _windows(encoded[:, None], window, pad_value=PAD_INDEX)[:, 0, :] != PAD_INDEX
            denominator = valid.sum(axis=1)
            for period in self.config["fourier_periods"]:
                phase = np.exp(-2j * np.pi * local_positions / period)
                amplitude = np.abs(np.sum(local_hydropathy * phase * valid, axis=1)) / denominator
                values.append(amplitude.astype(np.float32))
        gly = (encoded == AA_TO_INDEX["G"]).astype(np.float32)
        pro = (encoded == AA_TO_INDEX["P"]).astype(np.float32)
        for window in self.config["gly_pro_windows"]:
            valid = _windows(encoded[:, None], window, pad_value=PAD_INDEX)[:, 0, :] != PAD_INDEX
            denominator = valid.sum(axis=1).astype(np.float64)
            values.append((_windows(gly[:, None], window)[:, 0, :].sum(axis=1, dtype=np.float64) / denominator).astype(np.float32))
            values.append((_windows(pro[:, None], window)[:, 0, :].sum(axis=1, dtype=np.float64) / denominator).astype(np.float32))
        return np.stack(values, axis=1).astype(np.float32, copy=False)

    def transform_sequence(self, sequence: str, normalize: bool = True) -> np.ndarray:
        normalized = normalize_sequence(sequence) if normalize else sequence.upper()
        if not normalized:
            return np.empty((0, self.n_features), dtype=np.float32)
        encoded = np.asarray([AA_TO_INDEX[aa] for aa in normalized], dtype=np.int32)
        blocks = [self.base_block.transform(normalized)]
        blocks.extend(block.transform(normalized) for block in self.blocks)
        if "physchem" in self.groups:
            blocks.append(self._physchem(normalized, encoded))
        if "blosum62" in self.groups:
            blocks.append(self._blosum(encoded))
        if "patterns" in self.groups:
            blocks.append(self._patterns(normalized, encoded))
        output = np.concatenate(blocks, axis=1).astype(np.float32, copy=False)
        if self.selected_indices is not None:
            output = output[:, self.selected_indices]
        if output.shape != (len(normalized), self.n_features) or not np.isfinite(output).all():
            raise ValueError("v2 特征形状或数值异常")
        return output

    def transform_many(self, sequences: Sequence[str], normalize: bool = True) -> np.ndarray:
        matrices = [self.transform_sequence(sequence, normalize=normalize) for sequence in sequences]
        if not matrices:
            return np.empty((0, self.n_features), dtype=np.float32)
        return np.concatenate(matrices, axis=0).astype(np.float32, copy=False)

    def metadata(self) -> Dict[str, object]:
        metadata = self.base_extractor.metadata()
        metadata.update({
            "feature_schema_version": "2.0",
            "groups": list(self.groups), "windows": list(self.windows),
            "n_features": self.n_features,
            "feature_config_sha256": _config_hash(self.config),
            "base_feature_config_sha256": _config_hash(self.base_config),
            "block_dimensions": {str(block.window_size): block.n_features for block in self.blocks},
            "full_n_features": self.full_n_features,
            "selected_feature_indices": self.selected_indices.tolist() if self.selected_indices is not None else None,
            "selection_ratio": self.n_features / self.full_n_features,
            "feature_names": self.feature_names(),
            "feature_sources": {
                "base751": "feature_config.json",
                "multiscale": "NumPy padded full windows equivalent to legacy FeatureExtractor",
                "physchem": "feature_config_v2.json: Bhaskaran-Ponnuswamy flexibility and base properties",
                "blosum62": "feature_config_v2.json: embedded BLOSUM62",
                "patterns": "FASTA-only Shannon entropy, hydropathy Fourier amplitude, Gly/Pro density",
            },
        })
        return metadata
