# -*- coding: utf-8 -*-
"""protstruct q8 子命令。"""

from __future__ import annotations

import argparse
import sys
from typing import List, Optional

from ..fasta import FastaError, read_fasta
from .factory import MODEL_CHOICES, create_q8_predictor
from .io import state_string, write_outputs


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="protstruct q8", description="FASTA-only CPU Q8 secondary-structure prediction")
    subparsers = parser.add_subparsers(dest="command", required=True)
    predict = subparsers.add_parser("predict", help="Predict DSSP-8 labels from protein FASTA")
    predict.add_argument("fasta", help="Input protein FASTA")
    predict.add_argument("--engine", choices=MODEL_CHOICES, default="lite",
                        help="Prediction engine: lite Tiny-TCN (default) or large ONNX model")
    predict.add_argument("--model", default=None, help="Model directory override")
    predict.add_argument("--out", default="q8_results", help="Output directory")
    predict.add_argument("--threads", type=int, default=4, help="CPU threads (0-64)")
    predict.add_argument("--format", choices=("all", "fasta", "tsv", "json"), default="all")
    predict.add_argument("--states", type=int, choices=(8, 4, 3), default=8, help="Output Q8 (default), Q4, or Q3")
    predict.add_argument("--chunk-size", type=int, default=20000, help="Residue feature chunk size")
    predict.add_argument("--transition-strength", type=float, default=None, help="Optional first-order Viterbi strength; default from model metadata")
    state = subparsers.add_parser("state", help="Print one sequence's state string")
    state.add_argument("--sequence", required=True)
    state.add_argument("--states", type=int, choices=(8, 4, 3), default=8)
    state.add_argument("--engine", choices=MODEL_CHOICES, default="lite")
    state.add_argument("--model", default=None, help="Model directory override")
    state.add_argument("--threads", type=int, default=4)
    state.add_argument("--transition-strength", type=float, default=None)
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "state":
        try:
            predictor = create_q8_predictor(model=args.engine, model_dir=args.model,
                                            threads=args.threads, transition_strength=args.transition_strength)
            print(state_string(predictor.predict(args.sequence), args.states))
        except (ValueError, RuntimeError, OSError) as exc:
            print("Error: %s" % exc, file=sys.stderr)
            return 2
        return 0
    if args.command != "predict":
        parser.print_help()
        return 1
    try:
        records = read_fasta(args.fasta, max_sequences=None)
        if not records:
            raise FastaError("No sequences found in FASTA")
        predictor = create_q8_predictor(
            model=args.engine,
            model_dir=args.model,
            threads=args.threads,
            transition_strength=args.transition_strength,
            chunk_size=args.chunk_size,
        )
        predictions = predictor.predict_records(records)
        paths = write_outputs(
            args.out,
            predictions,
            [record.identifier for record in records],
            predictor.metadata,
            output_format=args.format,
            states=args.states,
        )
    except (FastaError, ValueError, RuntimeError, OSError) as exc:
        print("Error: %s" % exc, file=sys.stderr)
        return 2
    for path in paths:
        print(path)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
