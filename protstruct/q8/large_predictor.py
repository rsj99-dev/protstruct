# -*- coding: utf-8 -*-
"""可选的 ONNX Runtime MS-ResNet-BiGRU Q8 大型模型推理。"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import List, Optional, Sequence

from .alphabet import Q8_LABELS, normalize_sequence, q8_to_q3, q8_to_q4
from .postprocess import load_transition_matrix, viterbi
from .predictor import Q8Prediction

DEFAULT_MODEL_DIR = Path(__file__).resolve().parents[1] / "models" / "q8_large_msresbigru"
ENV_MODEL_DIR = "PROTSTRUCT_LARGE_MODEL_DIR"
ENV_PROVIDER = "PROTSTRUCT_LARGE_PROVIDER"
MAX_THREADS = 64


class LargeQ8Predictor:
    """仅在 large 模式加载 NumPy/onnxruntime，默认轻量版不受影响。"""

    def __init__(self, model_dir: Optional[str] = None, threads: int = 4,
                 transition_strength: Optional[float] = None,
                 providers: Optional[Sequence[str]] = None) -> None:
        if threads < 0 or threads > MAX_THREADS:
            raise ValueError("threads must be between 0 and %d" % MAX_THREADS)
        try:
            import numpy as np
            import onnxruntime as ort
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise RuntimeError(
                "The large model requires optional dependencies. Install with: pip install -e '.[large]'"
            ) from exc
        directory = Path(model_dir or os.environ.get(ENV_MODEL_DIR, str(DEFAULT_MODEL_DIR)))
        metadata_path = directory / "metadata.json"
        model_path = directory / "model.onnx"
        if not metadata_path.is_file() or not model_path.is_file():
            raise FileNotFoundError(
                "Large model files not found in %s (expected metadata.json and model.onnx)" % directory
            )
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if metadata.get("model_id") != "q8_large_msresbigru":
            raise ValueError("Unsupported large model id: %s" % metadata.get("model_id"))
        if metadata.get("architecture") != "ms_resnet_bigru":
            raise ValueError("Unsupported large model architecture")
        if tuple(metadata.get("label_order", ())) != Q8_LABELS:
            raise ValueError("Large model label order mismatch")
        if metadata.get("label_scheme") != "DSSP-8":
            raise ValueError("Unsupported large model label scheme")
        self._np = np
        self.metadata = metadata
        self.model_dir = directory
        self.threads = threads or min(os.cpu_count() or 1, MAX_THREADS)
        requested = list(providers or [os.environ.get(ENV_PROVIDER, "CPUExecutionProvider")])
        available = set(ort.get_available_providers())
        missing = [provider for provider in requested if provider not in available]
        if missing:
            raise RuntimeError("ONNX Runtime providers unavailable: %s; available: %s" % (
                ", ".join(missing), ", ".join(sorted(available))))
        options = ort.SessionOptions()
        options.intra_op_num_threads = max(1, min(self.threads, MAX_THREADS))
        options.inter_op_num_threads = 1
        options.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL
        self._session = ort.InferenceSession(str(model_path), sess_options=options, providers=requested)
        self._input_name = self._session.get_inputs()[0].name
        self.backend = "onnxruntime:" + ",".join(self._session.get_providers())
        strength = metadata.get("transition_strength", 0.0)
        self.transition_strength = float(strength if transition_strength is None else transition_strength)
        self.transition = load_transition_matrix(directory / "transition_matrix.json") \
            if self.transition_strength > 0 else None
        self.chunk_size = 0
        self.model_type = "ms_resnet_bigru"

    def predict_proba(self, sequence: str) -> List[List[float]]:
        sequence = normalize_sequence(sequence)
        if not sequence:
            raise ValueError("Empty protein sequence")
        alphabet = self.metadata.get("input_alphabet", "ACDEFGHIKLMNPQRSTVWY")
        aa_index = {residue: index for index, residue in enumerate(alphabet)}
        one_hot = self._np.zeros((1, len(sequence), len(alphabet)), dtype=self._np.float32)
        for position, residue in enumerate(sequence):
            index = aa_index.get(residue)
            if index is not None:
                one_hot[0, position, index] = 1.0
        values = self._session.run(None, {self._input_name: one_hot})[0]
        if values.shape != (1, len(sequence), 8):
            raise RuntimeError("Unexpected large-model output shape: %s" % (values.shape,))
        logits = values[0].astype(self._np.float32, copy=False)
        logits = logits - logits.max(axis=1, keepdims=True)
        exponent = self._np.exp(logits)
        probabilities = exponent / exponent.sum(axis=1, keepdims=True)
        if not self._np.isfinite(probabilities).all():
            raise RuntimeError("Non-finite large-model probabilities")
        return probabilities.tolist()

    def _prediction(self, sequence: str, probabilities: List[List[float]]) -> Q8Prediction:
        raw_states = [max(range(8), key=lambda index: row[index]) for row in probabilities]
        states = viterbi(probabilities, self.transition, self.transition_strength) \
            if self.transition is not None else raw_states
        q8 = "".join(Q8_LABELS[index] for index in states)
        raw_q8 = "".join(Q8_LABELS[index] for index in raw_states)
        return Q8Prediction(
            sequence=sequence, q8=q8, q3=q8_to_q3(q8), q4=q8_to_q4(q8),
            probabilities=probabilities,
            confidence=[max(row) for row in probabilities], raw_q8=raw_q8,
        )

    def predict(self, sequence: str) -> Q8Prediction:
        sequence = normalize_sequence(sequence)
        return self._prediction(sequence, self.predict_proba(sequence))

    def predict_records(self, records: Sequence) -> List[Q8Prediction]:
        output = []
        for record in records:
            sequence = normalize_sequence(record.sequence)
            if not sequence:
                raise ValueError("Empty protein sequence")
            output.append(self._prediction(sequence, self.predict_proba(sequence)))
        return output

    def predict_fasta(self, fasta_path: str) -> List[Q8Prediction]:
        from ..fasta import read_fasta

        return self.predict_records(read_fasta(fasta_path, max_sequences=None))
