# -*- coding: utf-8 -*-
"""Q8/Q4/Q3 FASTA、TSV 与 JSON 输出。"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Sequence

from .alphabet import Q8_LABELS
from .predictor import Q8Prediction


def state_string(prediction: Q8Prediction, states: int) -> str:
    if states == 8:
        return prediction.q8
    if states == 4:
        return prediction.q4
    if states == 3:
        return prediction.q3
    raise ValueError("states must be 8, 4, or 3")


def render_fasta(predictions: Sequence[Q8Prediction], identifiers: Sequence[str], states: int = 8) -> str:
    if len(predictions) != len(identifiers):
        raise ValueError("Prediction and identifier counts differ")
    lines = []
    for identifier, prediction in zip(identifiers, predictions):
        lines.append(">%s|Q%d" % (identifier, states))
        lines.append(state_string(prediction, states))
    return "\n".join(lines) + "\n"


def render_tsv(predictions: Sequence[Q8Prediction], identifiers: Sequence[str], states: int = 8) -> str:
    if len(predictions) != len(identifiers):
        raise ValueError("Prediction and identifier counts differ")
    header = ["sequence_id", "position_1based", "aa", "q8_pred", "q4_pred", "q3_pred", "state_pred", "confidence"]
    header.extend("p_%s" % label for label in Q8_LABELS)
    lines = ["\t".join(header)]
    for identifier, prediction in zip(identifiers, predictions):
        selected = state_string(prediction, states)
        for position, aa in enumerate(prediction.sequence):
            row = [
                identifier, str(position + 1), aa,
                prediction.q8[position], prediction.q4[position], prediction.q3[position],
                selected[position], "%.6f" % prediction.confidence[position],
            ]
            row.extend("%.6f" % value for value in prediction.probabilities[position])
            lines.append("\t".join(row))
    return "\n".join(lines) + "\n"


def render_json(predictions: Sequence[Q8Prediction], identifiers: Sequence[str], metadata: dict, states: int = 8) -> str:
    if len(predictions) != len(identifiers):
        raise ValueError("Prediction and identifier counts differ")
    sequences = []
    for identifier, prediction in zip(identifiers, predictions):
        selected = state_string(prediction, states)
        sequences.append({
            "id": identifier,
            "length": len(prediction.sequence),
            "q8": prediction.q8,
            "q4": prediction.q4,
            "q3": prediction.q3,
            "selected_states": selected,
            "raw_q8": prediction.raw_q8,
            "residue_predictions": [
                {
                    "position": position + 1,
                    "aa": aa,
                    "q8": prediction.q8[position],
                    "q4": prediction.q4[position],
                    "q3": prediction.q3[position],
                    "state_pred": selected[position],
                    "confidence": float(prediction.confidence[position]),
                    "probabilities": {
                        label: float(prediction.probabilities[position][index])
                        for index, label in enumerate(Q8_LABELS)
                    },
                }
                for position, aa in enumerate(prediction.sequence)
            ],
        })
    payload = {
        "tool": "protstruct",
        "model": metadata.get("model", "q8_tiny_tcn"),
        "model_version": metadata.get("model_version"),
        "label_scheme": "DSSP-8",
        "label_order": list(Q8_LABELS),
        "output_states": states,
        "prediction_mode": "sequence_only_cpu",
        "sequences": sequences,
    }
    return json.dumps(payload, ensure_ascii=False, indent=2) + "\n"


def write_outputs(
    out_dir: str,
    predictions: Sequence[Q8Prediction],
    identifiers: Sequence[str],
    metadata: dict,
    output_format: str = "all",
    states: int = 8,
) -> list:
    directory = Path(out_dir)
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    if output_format in ("all", "fasta"):
        path = directory / ("q%d_predictions.fasta" % states)
        path.write_text(render_fasta(predictions, identifiers, states), encoding="utf-8")
        paths.append(path)
    if output_format in ("all", "tsv"):
        path = directory / ("q%d_residue_predictions.tsv" % states)
        path.write_text(render_tsv(predictions, identifiers, states), encoding="utf-8")
        paths.append(path)
    if output_format in ("all", "json"):
        path = directory / ("q%d_predictions.json" % states)
        path.write_text(render_json(predictions, identifiers, metadata, states), encoding="utf-8")
        paths.append(path)
    return paths
