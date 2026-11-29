# -*- coding: utf-8 -*-
import json
import unittest

import numpy as np

from protstruct.q8.io import render_fasta, render_json, render_tsv
from protstruct.q8.predictor import Q8Prediction


class Q8OutputTests(unittest.TestCase):
    def setUp(self):
        probabilities = np.full((2, 8), (1.0 - 0.6) / 7.0, dtype=np.float32)
        probabilities[0, 0] = 0.6
        probabilities[1, 3] = 0.6
        self.prediction = Q8Prediction("AC", "HE", "HE", "HE", probabilities, probabilities.max(axis=1), "HE")

    def test_fasta(self):
        text = render_fasta([self.prediction], ["seq1"])
        self.assertEqual(text, ">seq1|Q8\nHE\n")

    def test_tsv(self):
        lines = render_tsv([self.prediction], ["seq1"]).splitlines()
        self.assertEqual(len(lines), 3)
        self.assertEqual(lines[1].split("\t")[:7], ["seq1", "1", "A", "H", "H", "H", "H"])
        self.assertAlmostEqual(float(lines[1].split("\t")[7]), 0.6, places=5)
        self.assertAlmostEqual(sum(float(value) for value in lines[1].split("\t")[8:]), 1.0, places=5)

    def test_json(self):
        payload = json.loads(render_json([self.prediction], ["seq1"], {"model_version": "test"}))
        self.assertEqual(payload["label_order"], list("HGIEBTSC"))
        self.assertEqual(payload["sequences"][0]["q8"], "HE")
        self.assertEqual(payload["sequences"][0]["q4"], "HE")


if __name__ == "__main__":
    unittest.main()
