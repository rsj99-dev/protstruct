# -*- coding: utf-8 -*-
import unittest

from protstruct.q8.postprocess import estimate_transition_matrix, viterbi


class Q8PostprocessTests(unittest.TestCase):
    def test_transition_rows_sum_to_one(self):
        matrix = estimate_transition_matrix(["HHHCCC", "HCCC"])
        self.assertEqual(len(matrix), 8)
        self.assertTrue(all(abs(sum(row) - 1.0) < 1e-12 for row in matrix))

    def test_zero_strength_is_argmax(self):
        probabilities = [[0.1] * 8 for _ in range(3)]
        probabilities[0][0] = 0.9
        probabilities[1][7] = 0.9
        probabilities[2][0] = 0.9
        self.assertEqual(viterbi(probabilities, [[0.125] * 8 for _ in range(8)], 0.0), [0, 7, 0])

    def test_viterbi_respects_transition(self):
        probabilities = [[0.6, 0.4] + [0.0] * 6, [0.6, 0.4] + [0.0] * 6]
        transition = [[0.99, 0.01] + [0.0] * 6, [0.01, 0.99] + [0.0] * 6] + [[0.125] * 8 for _ in range(6)]
        self.assertEqual(viterbi(probabilities, transition, 1.0), [0, 0])


if __name__ == "__main__":
    unittest.main()
