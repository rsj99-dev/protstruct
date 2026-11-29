# -*- coding: utf-8 -*-
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from protstruct.q8.predictor import DEFAULT_MODEL_DIR, Q8Predictor


@unittest.skipUnless((DEFAULT_MODEL_DIR / "model.txt").is_file(), "Q8 model not trained yet")
class Q8PredictorTests(unittest.TestCase):
    def test_prediction_contract(self):
        predictor = Q8Predictor(threads=1)
        sequence = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"
        prediction = predictor.predict(sequence)
        self.assertEqual(len(prediction.q8), len(sequence))
        self.assertEqual(len(prediction.q3), len(sequence))
        self.assertEqual(prediction.probabilities.shape, (len(sequence), 8))
        self.assertTrue(np.allclose(prediction.probabilities.sum(axis=1), 1.0, atol=1e-4))
        self.assertTrue(np.isfinite(prediction.probabilities).all())

    def test_thread_consistency(self):
        sequence = "ACDEFGHIKLMNPQRSTVWY" * 3
        first = Q8Predictor(threads=1).predict(sequence)
        second = Q8Predictor(threads=4).predict(sequence)
        self.assertEqual(first.q8, second.q8)
        self.assertTrue(np.allclose(first.probabilities, second.probabilities, atol=1e-5))

    def test_no_network_during_inference(self):
        predictor = Q8Predictor(threads=1)
        with mock.patch("urllib.request.urlopen", side_effect=RuntimeError("network disabled")):
            prediction = predictor.predict("ACDEFGHIKLMNPQRSTVWY")
        self.assertEqual(len(prediction.q8), 20)

    def test_empty_sequence_raises(self):
        with self.assertRaises(ValueError):
            Q8Predictor(threads=1).predict("")


if __name__ == "__main__":
    unittest.main()
