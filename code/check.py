"""Exhaustive finite cut checks and a separate check of the continuum root variance."""
from collections import Counter
from math import acos, cos, exp, pi, sin, sqrt


def matchings(n):
    def words(up, down, word):
        if down == n:
            stack = []
            partner = [-1] * (2*n)
            for i, opening in enumerate(word):
                if opening:
                    stack.append(i)
                else:
                    j = stack.pop()
                    partner[i] = j
                    partner[j] = i
            yield tuple(partner)
            return
        if up < n:
            yield from words(up+1, down, word+[True])
        if down < up:
            yield from words(up, down+1, word+[False])
    return list(words(0, 0, []))


def heights(partner):
    result = [0]
    for i, j in enumerate(partner):
        result.append(result[-1] + (1 if i < j else -1))
    return result


def rotate(partner, cut):
    length = len(partner)
    return tuple((partner[(a+cut) % length]-cut) % length for a in range(length))


def connected(top, bottom):
    v, pairs = 0, 0
    while True:
        v = bottom[top[v]]
        pairs += 1
        if v == 0:
            return 2*pairs == len(top)


def discrete(n):
    diagrams = matchings(n)
    lookup = set(diagrams)
    root_heights = {}
    new_heights = {}
    count_identities = 0
    for diagram in diagrams:
        h = heights(diagram)
        for i in range(2*n):
            new = rotate(diagram, i)
            assert new in lookup
            rotated_heights = heights(new)
            running_min = h[i]
            for j in range(i, 2*n+1):
                running_min = min(running_min, h[j])
                assert rotated_heights[j-i] == h[j]+h[i]-2*running_min
                count_identities += 1
        length = max(1, n//2)
        root_heights[diagram] = h[length]
        new_heights[diagram] = heights(rotate(diagram, n))[length]
    original = Counter()
    moved = Counter()
    for top in diagrams:
        for bottom in diagrams:
            if connected(top, bottom):
                original[root_heights[top],root_heights[bottom]] += 1
                moved[new_heights[top],new_heights[bottom]] += 1
    assert original == moved
    return sum(original.values()), count_identities


def continuum(theta):
    p = pi/theta
    # Radius squared has mean 2+2p. Integrate the squared normal projection.
    bins = 65536
    total = sum(sin((i+0.5)*theta/bins)**2 * sin((i+0.5)*pi/bins)**2
                for i in range(bins))
    integrated = (2+2*p) * 2*total/bins
    exact = (1+p)*(1 - sin(2*theta)/(2*theta)*p*p/(p*p-1))
    assert abs(integrated-exact) < 1e-11
    return exact


def cut_second_moment():
    """E[(B(1)-2 min B)^2] from the reflection-principle joint density of (m, y),
    m = -min B, y = B(1): density 2(y+2m)phi(y+2m) on m >= max(0, -y).
    For fixed m substitute d = y+2m, which runs over (m, infinity); integrate d^2 times the density
    by the midpoint rule in d, then in m, on [0, 12]. Compared with the value 3 of Lemma 4.1."""
    steps = 2400
    h = 12.0/steps
    inner = [0.0]*(steps+1)  # inner[k] = integral of 2 d^3 phi(d) over d in (k h, 12)
    for k in range(steps-1, -1, -1):
        d = (k+0.5)*h
        inner[k] = inner[k+1] + 2*d**3*exp(-d*d/2)/sqrt(2*pi)*h
    # outer integral over m in (0, 12): average inner over each cell
    value = sum(0.5*(inner[k]+inner[k+1])*h for k in range(steps))
    assert abs(value-3) < 1e-4
    return value


def full_shift_invariance(n):
    """Law of the whole path (H+, H-) of a uniform meander equals the law after every shift."""
    diagrams = matchings(n)
    meanders = [(t, b) for t in diagrams for b in diagrams if connected(t, b)]
    def paths(pairs):
        return Counter((tuple(heights(t)), tuple(heights(b))) for t, b in pairs)
    base = paths(meanders)
    for i in range(2*n):
        shifted = [(rotate(t, i), rotate(b, i)) for t, b in meanders]
        assert all(connected(t, b) for t, b in shifted)
        assert paths(shifted) == base
    return True


if __name__ == "__main__":
    counts = [1,2,8,42,262,1828,13820,110954]
    print("order,connected_pairs,cut_identities")
    for n, expected in enumerate(counts, start=1):
        count, identities = discrete(n)
        assert count == expected
        print(n, count, identities, sep=",")
    theta = pi*(17-sqrt(145))/12
    print("predicted theta, rho, root second moment:", theta, -cos(theta), continuum(theta))
    print("right-angle control root second moment:", continuum(pi/2))
    print("interior rerooted tangent second moment:", cut_second_moment())
    print("order,full_path_law_invariant_under_all_shifts")
    for n in range(1, 7):
        print(n, full_shift_invariance(n), sep=",")
