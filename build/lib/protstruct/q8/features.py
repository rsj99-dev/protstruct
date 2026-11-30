# -*- coding: utf-8 -*-
"""FASTA-only 局部窗口特征提取。"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np

from .alphabet import AA_ALPHABET, AA_TO_INDEX, ENCODING_ALPHABET, normalize_sequence

DEFAULT_CONFIG = Path(__file__).with_name("feature_config.json")


class FeatureExtractor:
    def __init__(
        self,
        radius: int = 8,
        window_size: Optional[int] = None,
        config: Optional[dict] = None,
        config_path: Optional[Path] = None,
        include_onehot: bool = True,
        include_properties: bool = True,
        include_stats: bool = True,
        include_dipeptides: bool = False,
    ) -> None:
        if radius < 0:
            raise ValueError("radius must be non-negative")
        if window_size is not None:
            if window_size < 1:
                raise ValueError("window_size must be positive")
            self.left_context = window_size // 2
            self.right_context = window_size - self.left_context - 1
        else:
            self.left_context = int(radius)
            self.right_context = int(radius)
        self.radius = self.left_context
        self.offsets = range(-self.left_context, self.right_context + 1)
        self.config = config or json.loads((config_path or DEFAULT_CONFIG).read_text(encoding="utf-8"))
        if self.config["alphabet"] != ENCODING_ALPHABET:
            raise ValueError("Feature alphabet does not match Q8 alphabet")
        self.include_onehot = include_onehot
        self.include_properties = include_properties
        self.include_stats = include_stats
        self.include_dipeptides = include_dipeptides
        self.property_names = list(self.config["properties"])
        self.property_table = {
            aa: np.asarray(values, dtype=np.float32)
            for aa, values in self.config["values"].items()
        }
        self.n_aa = len(ENCODING_ALPHABET)
        self.n_properties = len(self.property_names)
        self.dipeptide_index = {first + second: index for index, (first, second) in enumerate(
            (first, second) for first in AA_ALPHABET for second in AA_ALPHABET
        )}
        self.window_size = self.left_context + self.right_context + 1
        self.n_features = self._feature_count()

    def _feature_count(self) -> int:
        count = 0
        if self.include_onehot:
            count += self.window_size * self.n_aa
        if self.include_properties:
            count += self.window_size * self.n_properties
        if self.include_stats:
            count += 16
        if self.include_dipeptides:
            count += 400
        return count

    def feature_names(self) -> List[str]:
        names: List[str] = []
        if self.include_onehot:
            for offset in self.offsets:
                names.extend("aa_%+d_%s" % (offset, aa) for aa in ENCODING_ALPHABET)
        if self.include_properties:
            for offset in self.offsets:
                names.extend("prop_%+d_%s" % (offset, name) for name in self.property_names)
        if self.include_stats:
            for window in (3, 7):
                for name in ("hydrophobic", "positive", "negative", "glycine", "proline", "aromatic", "unknown"):
                    names.append("stat_r%d_%s" % (window, name))
            names.extend(("n_terminal", "c_terminal"))
        if self.include_dipeptides:
            names.extend("dipeptide_%s%s" % (first, second) for first in AA_ALPHABET for second in AA_ALPHABET)
        return names

    def _stats(self, sequence: str, position: int) -> np.ndarray:
        values = []
        for window in (3, 7):
            start = max(0, position - window)
            end = min(len(sequence), position + window + 1)
            local = sequence[start:end]
            table = np.stack([self.property_table[aa] for aa in local])
            values.extend([
                float(np.mean(table[:, 0] > 0)),
                float(np.mean(table[:, 3] > 0)),
                float(np.mean(table[:, 3] < 0)),
                float(np.mean(table[:, 5] > 0)),
                float(np.mean(table[:, 6] > 0)),
                float(np.mean(table[:, 4] > 0)),
                float(local.count("X") / len(local)),
            ])
        values.extend((float(position < 5), float(position >= len(sequence) - 5)))
        return np.asarray(values, dtype=np.float32)

    def _dipeptide_stats(self, sequence: str, position: int) -> np.ndarray:
        values = np.zeros(400, dtype=np.float32)
        start = max(1, position - 7)
        end = min(len(sequence) - 1, position + 7)
        count = 0
        for index in range(start, end + 1):
            pair = sequence[index - 1:index + 1]
            if pair in self.dipeptide_index:
                values[self.dipeptide_index[pair]] += 1.0
                count += 1
        if count:
            values /= count
        return values

    def transform_sequence(self, sequence: str, normalize: bool = True) -> np.ndarray:
        sequence = normalize_sequence(sequence) if normalize else sequence.upper()
        if not sequence:
            return np.empty((0, self.n_features), dtype=np.float32)
        output = np.zeros((len(sequence), self.n_features), dtype=np.float32)
        onehot_size = self.window_size * self.n_aa if self.include_onehot else 0
        property_size = self.window_size * self.n_properties if self.include_properties else 0
        for position in range(len(sequence)):
            cursor = 0
            if self.include_onehot:
                for window_index, offset in enumerate(self.offsets):
                    absolute = position + offset
                    aa = sequence[absolute] if 0 <= absolute < len(sequence) else "-"
                    output[position, cursor + window_index * self.n_aa + AA_TO_INDEX[aa]] = 1.0
                cursor += onehot_size
            if self.include_properties:
                for window_index, offset in enumerate(self.offsets):
                    absolute = position + offset
                    aa = sequence[absolute] if 0 <= absolute < len(sequence) else "-"
                    start = cursor + window_index * self.n_properties
                    output[position, start:start + self.n_properties] = self.property_table[aa]
                cursor += property_size
            if self.include_stats:
                output[position, cursor:cursor + 16] = self._stats(sequence, position)
                cursor += 16
            if self.include_dipeptides:
                output[position, cursor:cursor + 400] = self._dipeptide_stats(sequence, position)
        if not np.isfinite(output).all():
            raise ValueError("Non-finite feature value")
        return output

    def transform_many(self, sequences: Sequence[str], normalize: bool = True) -> np.ndarray:
        matrices = [self.transform_sequence(sequence, normalize=normalize) for sequence in sequences]
        if not matrices:
            return np.empty((0, self.n_features), dtype=np.float32)
        return np.concatenate(matrices, axis=0)

    def metadata(self) -> Dict[str, object]:
        return {
            "feature_config_version": self.config["version"],
            "radius": self.radius,
            "left_context": self.left_context,
            "right_context": self.right_context,
            "window_size": self.window_size,
            "alphabet": ENCODING_ALPHABET,
            "include_onehot": self.include_onehot,
            "include_properties": self.include_properties,
            "include_stats": self.include_stats,
            "include_dipeptides": self.include_dipeptides,
            "n_features": self.n_features,
            "properties": self.property_names,
        }
