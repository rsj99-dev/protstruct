# -*- coding: utf-8 -*-
import math
import subprocess
import sys
import unittest
from pathlib import Path
from unittest import mock

from protstruct.q8.predictor import DEFAULT_MODEL_DIR, Q8Predictor


@unittest.skipUnless((DEFAULT_MODEL_DIR / "model.bin").is_file(), "Q8 model not trained yet")
class Q8PredictorTests(unittest.TestCase):
    def test_prediction_contract(self):
        predictor = Q8Predictor(threads=1)
        sequence = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"
        prediction = predictor.predict(sequence)
        self.assertEqual(len(prediction.q8), len(sequence))
        self.assertEqual(len(prediction.q3), len(sequence))
        self.assertEqual(len(prediction.probabilities), len(sequence))
        self.assertTrue(all(len(row) == 8 for row in prediction.probabilities))
        self.assertTrue(all(abs(sum(row) - 1.0) < 1e-4 for row in prediction.probabilities))
        self.assertTrue(all(math.isfinite(value) for row in prediction.probabilities for value in row))
        self.assertEqual(predictor.metadata["model"], "q8_tiny_tcn")
        self.assertEqual(predictor.metadata["model_version"], "1.0.0")

    def test_thread_consistency(self):
        sequence = "ACDEFGHIKLMNPQRSTVWY" * 3
        first = Q8Predictor(threads=1).predict(sequence)
        second = Q8Predictor(threads=4).predict(sequence)
        self.assertEqual(first.q8, second.q8)
        self.assertLess(max(abs(left - right) for row_a, row_b in zip(first.probabilities, second.probabilities)
                            for left, right in zip(row_a, row_b)), 1e-5)

    def test_no_network_during_inference(self):
        predictor = Q8Predictor(threads=1)
        with mock.patch("urllib.request.urlopen", side_effect=RuntimeError("network disabled")):
            prediction = predictor.predict("ACDEFGHIKLMNPQRSTVWY")
        self.assertEqual(len(prediction.q8), 20)

    def test_stdlib_fallback(self):
        sequence = "ACDEFGHIKLMNPQRSTVWY" * 3
        rust = Q8Predictor(threads=1).predict(sequence)
        predictor = Q8Predictor(threads=1)
        with mock.patch("protstruct.rust_core.predict_q8_rust", return_value=None):
            fallback = predictor.predict(sequence)
        self.assertEqual(predictor.backend, "python-stdlib")
        self.assertEqual(fallback.q8, rust.q8)
        self.assertEqual(fallback.q3, rust.q3)
        self.assertLess(max(abs(left - right) for row_a, row_b in zip(rust.probabilities, fallback.probabilities)
                            for left, right in zip(row_a, row_b)), 1e-5)

    def test_no_site_packages_required(self):
        code = (
            "import sys; sys.path.insert(0, %r); "
            "from protstruct.q8.predictor import Q8Predictor; "
            "p=Q8Predictor(threads=1); r=p.predict('ACDEFGHIKLMNPQRSTVWY'); "
            "print(p.backend, len(r.q8))"
        ) % str(Path(__file__).resolve().parents[1])
        completed = subprocess.run([sys.executable, "-S", "-B", "-c", code], capture_output=True,
                                   text=True, check=False, timeout=60)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn("rust 20", completed.stdout)

    def test_empty_sequence_raises(self):
        with self.assertRaises(ValueError):
            Q8Predictor(threads=1).predict("")


if __name__ == "__main__":
    unittest.main()
