# -*- coding: utf-8 -*-
"""统一的 FASTA-only Q8 预测接口，默认 Tiny-TCN 无需 NumPy/PyTorch。"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Sequence

from .alphabet import Q8_LABELS, normalize_sequence, q8_to_q3, q8_to_q4
from .metadata import load_metadata, validate_feature_metadata, validate_tiny_tcn_metadata
from .postprocess import load_transition_matrix, viterbi

DEFAULT_MODEL_DIR = Path(__file__).resolve().parents[1] / "models" / "q8_tiny_tcn"


@dataclass
class Q8Prediction:
    sequence: str
    q8: str
    q3: str
    q4: str
    probabilities: List[List[float]]
    confidence: List[float]
    raw_q8: str


class Q8Predictor:
    def __init__(
        self,
        model_dir: Optional[str] = None,
        threads: int = 4,
        transition_strength: Optional[float] = None,
        chunk_size: int = 20000,
    ) -> None:
        self.model_dir = Path(model_dir) if model_dir else DEFAULT_MODEL_DIR
        self.metadata = load_metadata(str(self.model_dir))
        if threads < 0 or threads > 64:
            raise ValueError("threads must be between 0 and 64")
        self.threads = threads
        self.chunk_size = int(chunk_size)
        if self.chunk_size <= 0:
            raise ValueError("chunk_size must be positive")
        self.transition_strength = float(self.metadata.get("transition_strength", 0.0) if transition_strength is None else transition_strength)
        self.transition = load_transition_matrix(self.model_dir / "transition_matrix.json") if self.transition_strength > 0 else None
        self.model_type = self.metadata["model_type"]
        self.scaler_mean = None
        self.scaler_std = None
        self.extractor = None
        self.model = None
        self._fallback = None
        self.backend = None
        if self.model_type == "tiny_tcn":
            validate_tiny_tcn_metadata(self.metadata)
            if not (self.model_dir / "model.bin").is_file():
                raise FileNotFoundError("Tiny-TCN model.bin not found: %s" % self.model_dir)
        else:
            self._load_legacy_model()

    def _load_legacy_model(self) -> None:
        if self.metadata.get("feature_schema_version") == "2.0":
            from .features_v2 import MultiscaleFeatureExtractor
            base_config = self.model_dir / "base_feature_config.json"
            self.extractor = MultiscaleFeatureExtractor(
                groups=self.metadata.get("groups", []), windows=self.metadata.get("windows", []),
                config_path=self.model_dir / "feature_config.json",
                base_config_path=base_config if base_config.is_file() else None,
                selected_indices=self.metadata.get("selected_feature_indices"),
            )
        else:
            from .features import FeatureExtractor
            self.extractor = FeatureExtractor(
                radius=int(self.metadata["radius"]),
                include_onehot=bool(self.metadata["include_onehot"]),
                include_properties=bool(self.metadata["include_properties"]),
                include_stats=bool(self.metadata["include_stats"]),
                include_dipeptides=bool(self.metadata.get("include_dipeptides", False)),
            )
        validate_feature_metadata(self.metadata, self.extractor.metadata())
        if self.model_type == "lightgbm":
            try:
                import lightgbm as lgb
            except ImportError as exc:
                raise RuntimeError("Legacy LightGBM model requires the legacy-lightgbm extra") from exc
            self.model = lgb.Booster(model_str=(self.model_dir / "model.txt").read_text(encoding="utf-8"))
        elif self.model_type == "logistic_regression":
            try:
                import joblib
                import numpy as np
            except ImportError as exc:
                raise RuntimeError("Legacy logistic regression requires the legacy-lightgbm extra") from exc
            self.model = joblib.load(self.model_dir / "model.joblib")
            scaler = json.loads((self.model_dir / "scaler.json").read_text(encoding="utf-8"))
            self.scaler_mean = np.asarray(scaler["mean"], dtype=np.float32)
            self.scaler_std = np.asarray(scaler["std"], dtype=np.float32)
        else:
            raise ValueError("Unsupported Q8 model type: %s" % self.model_type)

    @staticmethod
    def _validate_probabilities(probabilities: Sequence[Sequence[float]], length: int) -> None:
        if len(probabilities) != length or any(len(row) != 8 for row in probabilities):
            raise RuntimeError("Q8 probability shape mismatch")
        if any(not math.isfinite(float(value)) for row in probabilities for value in row):
            raise RuntimeError("Non-finite Q8 probabilities")
        if any(abs(sum(row) - 1.0) > 1e-4 for row in probabilities):
            raise RuntimeError("Q8 probabilities do not sum to one")

    def _tiny_probabilities(self, sequences: Sequence[str]) -> Optional[List[List[List[float]]]]:
        from ..rust_core import predict_q8_rust
        matrices = predict_q8_rust(sequences, str(self.model_dir / "model.bin"), self.threads)
        if matrices is not None:
            self.backend = "rust"
            return matrices
        if self._fallback is None:
            from .tiny_tcn import TinyTCN
            self._fallback = TinyTCN(self.model_dir / "model.bin")
        self.backend = "python-stdlib"
        return [self._fallback.predict(sequence) for sequence in sequences]

    def predict_proba(self, sequence: str) -> List[List[float]]:
        sequence = normalize_sequence(sequence)
        if not sequence:
            raise ValueError("Empty protein sequence")
        if self.model_type == "tiny_tcn":
            probabilities = self._tiny_probabilities([sequence])[0]
        else:
            import numpy as np
            features = self.extractor.transform_sequence(sequence, normalize=False)
            if self.scaler_mean is not None:
                features = (features - self.scaler_mean) / self.scaler_std
            outputs = []
            for start in range(0, len(features), self.chunk_size):
                chunk = features[start:start + self.chunk_size]
                values = self.model.predict(chunk, num_threads=self.threads) if self.model_type == "lightgbm" else self.model.predict_proba(chunk)
                outputs.append(np.asarray(values, dtype=np.float32))
            probabilities = np.concatenate(outputs, axis=0).tolist()
        self._validate_probabilities(probabilities, len(sequence))
        return probabilities

    def _prediction(self, sequence: str, probabilities: List[List[float]]) -> Q8Prediction:
        raw_states = [max(range(8), key=lambda index: row[index]) for row in probabilities]
        states = viterbi(probabilities, self.transition, self.transition_strength) if self.transition is not None else raw_states
        q8 = "".join(Q8_LABELS[index] for index in states)
        raw_q8 = "".join(Q8_LABELS[index] for index in raw_states)
        return Q8Prediction(
            sequence=sequence, q8=q8, q3=q8_to_q3(q8), q4=q8_to_q4(q8),
            probabilities=probabilities, confidence=[max(row) for row in probabilities], raw_q8=raw_q8,
        )

    def predict(self, sequence: str) -> Q8Prediction:
        sequence = normalize_sequence(sequence)
        return self._prediction(sequence, self.predict_proba(sequence))

    def predict_records(self, records: Sequence) -> List[Q8Prediction]:
        sequences = [normalize_sequence(record.sequence) for record in records]
        if any(not sequence for sequence in sequences):
            raise ValueError("Empty protein sequence")
        if self.model_type == "tiny_tcn":
            matrices = self._tiny_probabilities(sequences)
            for sequence, probabilities in zip(sequences, matrices):
                self._validate_probabilities(probabilities, len(sequence))
            return [self._prediction(sequence, probabilities) for sequence, probabilities in zip(sequences, matrices)]
        return [self.predict(sequence) for sequence in sequences]

    def predict_fasta(self, fasta_path: str) -> List[Q8Prediction]:
        from ..fasta import read_fasta
        return self.predict_records(read_fasta(fasta_path, max_sequences=None))
