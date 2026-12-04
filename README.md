# The arch walk of a uniform meander does not converge to a quadrant Brownian excursion with nonzero correlation

Yitzchak Shmalo, December 2026.

DOI: https://doi.org/10.5281/zenodo.24844211

The arches of a meander above and below the line form two noncrossing matchings, and their heights form a
two-dimensional lattice walk. Gwynne, Holden and Sun conjectured that this walk, for a uniform meander, converges to the
correlated Brownian excursion of the mating-of-trees theorem for the unit area quantum sphere, with correlation
-cos(pi gamma^2/4) and gamma^2 = (17 - sqrt(145))/3. In an update they state that they now expect a different limit.
The paper proves that this excursion is not a subsequential scaling limit of the walk under any deterministic
normalization of the two coordinates. More generally, no unit-duration Brownian excursion in the quadrant with nonzero
correlation is such a limit. The proof compares two one-time laws. Moving the starting crossing of a meander forward by
i crossings preserves the uniform law, and the height at position j - i of the new meander is
H(i) + H(j) - 2 min_[i,j] H. If a limit X of excursion type existed, this would give
X(t) = X(r) + X(r+t) - 2 min_[r,r+t] X in law; since a Brownian excursion has Brownian increments at an interior time r,
the right side divided by sqrt(t) converges, as t -> 0, to the time-one law of a three-dimensional Bessel process. The
left side divided by sqrt(t) converges to an explicit law, computed in the paper, and the two limits differ unless the
correlation is zero.

## Files

- `main.tex`, `main.pdf`: the paper.
- `code/check.py`: exact meander counts for small orders, the shift identity and shift invariance on all meanders of
  small order, and the second moment used in the proof; see `code/README.md`. Python 3 standard library only.

## License

Text: CC BY 4.0. Code: MIT.
