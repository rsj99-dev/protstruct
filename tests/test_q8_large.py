# -*- coding: utf-8 -*-
"""可选大型 ONNX Q8 模型的集成测试。"""

from __future__ import annotations

import importlib.util
import math
import sys
import tempfile
import unittest
from pathlib import Path

SOFTWARE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOFTWARE))

from protstruct import __version__, predict_secondary_structure  # noqa: E402
from protstruct.q8.factory import create_q8_predictor  # noqa: E402
from protstruct.q8.large_predictor import DEFAULT_MODEL_DIR, LargeQ8Predictor  # noqa: E402

HAS_RUNTIME = bool(importlib.util.find_spec("numpy") and importlib.util.find_spec("onnxruntime"))
HAS_MODEL = (DEFAULT_MODEL_DIR / "model.onnx").is_file() and (DEFAULT_MODEL_DIR / "metadata.json").is_file()


@unittest.skipUnless(HAS_RUNTIME and HAS_MODEL, "Large ONNX runtime or model is unavailable")
class LargeQ8PredictorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.predictor = LargeQ8Predictor(threads=2)
        cls.sequence = "ACDEFGHIKLMNPQRSTVWY" * 3

    def test_prediction_contract(self):
        prediction = self.predictor.predict(self.sequence)
        self.assertEqual(__version__, "1.0.0")
        self.assertEqual(self.predictor.metadata["model_version"], "1.0.0")
        self.assertEqual(self.predictor.metadata["architecture"], "ms_resnet_bigru")
        self.assertEqual(len(prediction.q8), len(self.sequence))
        self.assertEqual(len(prediction.q3), len(self.sequence))
        self.assertEqual(len(prediction.q4), len(self.sequence))
        self.assertTrue(all(len(row) == 8 for row in prediction.probabilities))
        self.assertTrue(all(math.isfinite(value) for row in prediction.probabilities for value in row))
        self.assertTrue(all(abs(sum(row) - 1.0) < 1e-4 for row in prediction.probabilities))
        self.assertIn("onnxruntime", self.predictor.backend)

    def test_factory_and_public_api(self):
        self.assertIsInstance(create_q8_predictor("large", threads=1), LargeQ8Predictor)
        result = predict_secondary_structure(self.sequence, model="large", threads=2)
        self.assertEqual(len(result.ss), len(self.sequence))
        q3 = predict_secondary_structure(self.sequence, states=3, model="large", threads=2)
        self.assertEqual(len(q3.ss), len(self.sequence))
        self.assertTrue(set(q3.ss) <= set("HEC"))

    def test_missing_model_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(FileNotFoundError):
                LargeQ8Predictor(model_dir=directory, threads=1)

    def test_unknown_model_name(self):
        with self.assertRaises(ValueError):
            create_q8_predictor("unknown")


if __name__ == "__main__":
    unittest.main()
