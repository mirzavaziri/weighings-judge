# How many weighings does it take to convince a judge?

Verification code for the paper *How many weighings does it take to convince a judge?* by
**Madjid Mirzavaziri** and **Daniel Yaqubi** ([paper page](https://mirzavaziri.arith.land/papers/weighings-judge/)).

Archived version: [doi:10.5281/zenodo.25633069](https://doi.org/10.5281/zenodo.25633069).

An expert knows which of n genuine and n heavier counterfeit coins is which and must prove it to a judge
with a balance scale, always putting equally many coins on the two pans. The paper finds the least number
of weighings w(n) for small n (so Freivald's seven-against-seven puzzle needs exactly three), builds
proofs from sign matrices whose negative inverse is nonnegative, and shows that k weighings certify at
most k^((1/2+o(1))k) pairs.

## What `weighings_judge.py` checks

Each line of the output is PASS or FAIL against the value stated in the paper.

| part of the paper | check |
|---|---|
| Prop. 3.1, Prop. 6.1(1) | exhaustive search over one weighing: w(n) = 1 exactly for n <= 2; w(r,s) = 1 iff r = 1 or r = s = 2 (r <= s <= 8) |
| Thm. 3.3, Section 6 | exhaustive search over the nine types of two weighings for 1 <= r <= s <= 8: w(n) = 2 for n = 3, 4, none for n = 5..8; w(r,s) = 2 for r = 2, 3; w(4,4) = 2 < 3 = w(4,5) |
| Prop. 3.2 | the halving strategy is a proof for every n <= 2^k, k <= 5 |
| Table 1 | the caption, equal pans, margins (1, 2, 1), the mirror structure, and an exact count of the consistent hypotheses among all C(24,12) (it is 1) |
| Section 4 | the thirty-two-pair design with four weighings (exact count, two methods) |
| Thm. 4.1 | every admissible k x k matrix with k <= 3 gives a proof; the halving matrices; the 5 x 5 example, its inverse and its 87-pair proof |
| Lemma 4.2 | 1542 borderings: sign matrix, determinant, the stated inverse and the new entry sum |
| Table 2 | S(k) = 1, 3, 9, 27 for k <= 4 by exhaustive search; witness matrices for S(5) >= 87, S(6) >= 347, S(8) >= 5393; f(k) >= 2, 4, 12, 32 |
| Problem 7.2 | proofs with three weighings for n = 9 and n = 10 |

A hypothesis is counted by how many coins of each type it calls counterfeit, weighted by binomial
coefficients, so the counts are exact. Some lines are printed as NOTE and are not counted as checks; they
are claims that come from the authors' own searches and that our searches did not reproduce (see the
output).

`witnesses.py` holds the 6 x 6 and 8 x 8 matrices found by `beam_search.py`, a beam search over the
bordering process of Lemma 4.2. The beam search is not needed to run the checks.

## Running

```bash
python3 weighings_judge.py
```

Python 3.8 or later, standard library only. A run takes about 25 seconds; the output of one run is in
`RESULTS.txt`.

## License

MIT. See `LICENSE`.
