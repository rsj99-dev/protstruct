# -*- coding: utf-8 -*-
"""统一的 FASTA-only Q8 预测接口。"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

from .alphabet import Q8_LABELS, normalize_sequence, q8_to_q3, q8_to_q4
from .features import FeatureExtractor
from .metadata import load_metadata, validate_feature_metadata
from .postprocess import load_transition_matrix, viterbi

DEFAULT_MODEL_DIR = Path(__file__).resolve().parents[1] / "models" / "q8_lightweight_ml"


@dataclass
class Q8Prediction:
    sequence: str
    q8: str
    q3: str
    q4: str
    probabilities: np.ndarray
    confidence: np.ndarray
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
        self.extractor = FeatureExtractor(
            radius=int(self.metadata["radius"]),
            include_onehot=bool(self.metadata["include_onehot"]),
            include_properties=bool(self.metadata["include_properties"]),
            include_stats=bool(self.metadata["include_stats"]),
            include_dipeptides=bool(self.metadata.get("include_dipeptides", False)),
        )
        validate_feature_metadata(self.metadata, self.extractor.metadata())
        if threads < 0 or threads > 64:
            raise ValueError("threads must be between 0 and 64")
        self.threads = threads
        self.chunk_size = int(chunk_size)
        if self.chunk_size <= 0:
            raise ValueError("chunk_size must be positive")
        self.transition_strength = float(self.metadata.get("transition_strength", 0.0) if transition_strength is None else transition_strength)
        self.transition = None
        if self.transition_strength > 0:
            self.transition = load_transition_matrix(self.model_dir / "transition_matrix.json")
        self.model_type = self.metadata["model_type"]
        self.scaler_mean = None
        self.scaler_std = None
        if self.model_type == "lightgbm":
            try:
                import lightgbm as lgb
            except ImportError as exc:
                raise RuntimeError("LightGBM is required for Q8 prediction: pip install lightgbm") from exc
            self.model = lgb.Booster(model_str=(self.model_dir / "model.txt").read_text(encoding="utf-8"))
        elif self.model_type == "logistic_regression":
            try:
                import joblib
            except ImportError as exc:
                raise RuntimeError("scikit-learn/joblib is required for this Q8 model") from exc
            self.model = joblib.load(self.model_dir / "model.joblib")
            scaler = json.loads((self.model_dir / "scaler.json").read_text(encoding="utf-8"))
            self.scaler_mean = np.asarray(scaler["mean"], dtype=np.float32)
            self.scaler_std = np.asarray(scaler["std"], dtype=np.float32)
        else:
            raise ValueError("Unsupported Q8 model type: %s" % self.model_type)

    def predict_proba(self, sequence: str) -> np.ndarray:
        sequence = normalize_sequence(sequence)
        if not sequence:
            raise ValueError("Empty protein sequence")
        features = self.extractor.transform_sequence(sequence, normalize=False)
        if self.scaler_mean is not None:
            features = (features - self.scaler_mean) / self.scaler_std
        outputs = []
        for start in range(0, len(features), self.chunk_size):
            chunk = features[start:start + self.chunk_size]
            if self.model_type == "lightgbm":
                probabilities = self.model.predict(chunk, num_threads=self.threads)
            else:
                probabilities = self.model.predict_proba(chunk)
            outputs.append(np.asarray(probabilities, dtype=np.float32))
        probabilities = np.concatenate(outputs, axis=0)
        if probabilities.shape != (len(sequence), 8):
            raise RuntimeError("Q8 probability shape mismatch")
        if not np.isfinite(probabilities).all():
            raise RuntimeError("Non-finite Q8 probabilities")
        row_sums = probabilities.sum(axis=1)
        if not np.allclose(row_sums, 1.0, atol=1e-4):
            raise RuntimeError("Q8 probabilities do not sum to one")
        return probabilities

    def predict(self, sequence: str) -> Q8Prediction:
        sequence = normalize_sequence(sequence)
        probabilities = self.predict_proba(sequence)
        raw_states = probabilities.argmax(axis=1)
        states = raw_states
        if self.transition is not None and self.transition_strength > 0:
            states = viterbi(probabilities, self.transition, self.transition_strength)
        q8 = "".join(Q8_LABELS[index] for index in states)
        raw_q8 = "".join(Q8_LABELS[index] for index in raw_states)
        return Q8Prediction(
            sequence=sequence,
            q8=q8,
            q3=q8_to_q3(q8),
            q4=q8_to_q4(q8),
            probabilities=probabilities,
            confidence=probabilities.max(axis=1),
            raw_q8=raw_q8,
        )

    def predict_records(self, records: Sequence) -> List[Q8Prediction]:
        return [self.predict(record.sequence) for record in records]

    def predict_fasta(self, fasta_path: str) -> List[Q8Prediction]:
        from ..fasta import read_fasta

        return self.predict_records(read_fasta(fasta_path, max_sequences=None))
