# Scripts for "The arch walk of a uniform meander does not converge to a quadrant Brownian excursion with nonzero correlation"

Repository: https://github.com/yspennstate/meander-arch-walk-no-correlated-excursion

The script needs Python 3 and its standard library only. It runs in a few seconds.

```sh
python3 check.py
```

## `check.py`

The script builds every noncrossing perfect matching of `{1,...,2n}` from Dyck words, for n = 1,...,8.

1. **Cut identity (Lemma 2.2).** For every matching, every shift `i` and every cut `j >= i` (no wrap-around), it
   rotates the matching by `i` and compares the new height at `j-i` with `H(i)+H(j)-2*min_{[i,j]} H`. It also asserts
   that every rotated matching is again a noncrossing matching. A mismatch stops the script with an assertion error.
2. **Meanders and rotation invariance (Lemmas 2.1-2.2).** It lists all ordered pairs of matchings whose union is a
   single loop, which are the meanders of order n. Among these it compares the joint histogram of
   (upper height, lower height) at the cut `max(1, n//2)` before and after rotating the meander by `n`. The script
   asserts that the two histograms are equal and that the meander counts match 1, 2, 8, 42, 262, 1828, 13820, 110954.
3. **Second moment (Remark 4.4).** For the wedge opening θ = πγ²/4 with γ² = (17−√145)/3, it integrates
   (2+2p)·sin²φ against the angular density (2/θ)·sin²(pφ) by the midpoint rule with 65536 cells. It asserts agreement
   with the closed form (1+p)(1 − (sin2θ/2θ)·p²/(p²−1)) to 1e-11. It does the same at θ = π/2.
4. **Second moment of the cut variable (Lemma 4.1).** It computes E Ψ², Ψ = B(1) − 2 min B, by quadrature from the
   reflection-principle joint density 2(y+2m)φ(y+2m) of (−min B, B(1)), and asserts that it equals 3 to 1e-4.
5. **Full shift invariance (Lemma 2.1).** For n = 1,…,6 it compares the law of the whole height path
   (H⁺(0..2n), H⁻(0..2n)) of a uniform meander with the law after every shift ϱ_i, i = 0,…,2n−1. It also asserts that
   every shifted meander is again connected.

### What it prints

```
order,connected_pairs,cut_identities
1,1,5
2,2,28
3,8,135
4,42,616
5,262,2730
6,1828,11880
7,13820,51051
8,110954,217360
predicted theta, rho, root second moment: 1.2981075037321606 -0.26932187877680897 2.5960719000631554
right-angle control root second moment: 3.0
interior rerooted tangent second moment: 3.0000000000000018
order,full_path_law_invariant_under_all_shifts
1,True
2,True
3,True
4,True
5,True
6,True
```

- `order`: n.
- `connected_pairs`: the number of meanders of order n.
- `cut_identities`: the number of (matching, i, j) triples for which the identity of Lemma 2.2 was compared.
- `predicted theta, rho, root second moment`: θ ≈ 1.29811, ρ* = −cos θ ≈ −0.26932, and E Υ² ≈ 2.59607 at the
  correlation of Corollary 1.2.
- `right-angle control root second moment`: E Υ² = 3 at ρ = 0 (θ = π/2, p = 2).
- `interior rerooted tangent second moment`: E Ψ², the second moment of the cut variable (Lemma 4.1), computed by
  quadrature (exact value 3).
- `full_path_law_invariant_under_all_shifts`: `True` when the whole path law is unchanged by all 2n shifts.
