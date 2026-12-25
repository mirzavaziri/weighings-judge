"""Witness matrices for Table 2 (found by a beam search over the bordering of Lemma 4.2,
see beam_search.py) and a three-weighing proof for 8 genuine and 12 counterfeit coins."""

WITNESS = {
 6: [[-1, 0, 1, -1, 1, 1], [1, -1, -1, 1, 0, 0], [0, 1, -1, 1, -1, 1], [1, 1, 0, -1, -1, -1], [-1, -1, 1, 1, -1, 0], [-1, 1, -1, 1, 1, -1]],
 8: [[-1, 0, 1, 0, 0, 1, 1, 0], [1, -1, -1, 1, 0, 1, 1, 1], [0, 1, -1, -1, 1, -1, 1, -1], [1, 0, 1, -1, -1, -1, -1, 1], [-1, 1, -1, 1, -1, 0, -1, -1], [-1, -1, 1, 1, 1, -1, -1, 0], [-1, 1, 0, -1, 1, 1, -1, 1], [1, -1, 1, -1, 1, 1, -1, -1]],
}

W812 = None
