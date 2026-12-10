"""Exact checks for two centered facet-wall computations, using only fractions."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O to enable all checks.")


def integrate_linear_factors(end_values, depth_power=0):
    """Integral of u**depth_power times the product of 1-u+v*u."""
    coeffs = [F(1)]
    for val in end_values:
        nxt = [F(0)] * (len(coeffs) + 1)
        for i, coeff in enumerate(coeffs):
            nxt[i] += coeff
            nxt[i + 1] += (val - 1) * coeff
        coeffs = nxt
    return sum(coeff / (i + depth_power + 1) for i, coeff in enumerate(coeffs))


rows = ((4, -2, 3), (10, -12, 12), (21, 48, 21),
        (12, 48, 30), (3, 18, 24))
# Degree bounds follow from the four linear factors in J, multiplied by A.
for r, s in product(range(5), range(3)):
    area = integrate_linear_factors([r, s])
    first = integrate_linear_factors([r, s], 1)
    tangent = integrate_linear_factors([r, r, r, s])
    polynomial = sum(c * r**i * s**j for i, row in enumerate(rows)
                     for j, c in enumerate(row))
    assert 120 * (3 * area * tangent - 2 * first) == polynomial
for a, b, c in rows[:2]:
    assert c > 0 and b*b < 4*a*c
assert all(coefficient > 0 for row in rows[2:] for coefficient in row)

# On a linear homothetic frustum the cleared moment formula has degree at most eight.
for r in range(9):
    area = integrate_linear_factors([r, r])
    first = integrate_linear_factors([r, r], 1)
    tangent = integrate_linear_factors([r, r, r, r])
    assert 4 * (1 + r + r*r) * (1 + r + r**2 + r**3 + r**4) * first == (
        5 * (1 + 2*r + 3*r**2) * area * tangent)
    assert (1 + r + r*r) * (1 + r + r**2 + r**3 + r**4) - (
        1 + 2*r + 3*r**2) == r**3 * (3 + 3*r + 2*r*r + r**3)

print("Prismatoid transverse wall: polynomial identity and positive rows verified.")
print("Frustum transverse wall: moment formula and 5/4 bound verified.")


def integrate_profiles(*profiles):
    """Integrate a product of piecewise linear profiles on a grid of thirds."""
    value = F(0)
    for k in range(3):
        poly = [F(1)]
        for profile in profiles:
            left = profile[k]
            slope = profile[k + 1] - left
            out = [F(0)] * (len(poly) + 1)
            for i, coeff in enumerate(poly):
                out[i] += coeff * left
                out[i + 1] += coeff * slope
            poly = out
        value += sum(c / (i + 1) for i, c in enumerate(poly)) / 3
    return value


depth = tuple(F(i, 3) for i in range(4))
base = tuple(1 - u for u in depth)
heights = tuple(map(F, (0, "1/2", 1, "3/2", 2, 3)))
profiles = []
for interior1, interior2, end in product(heights, repeat=3):
    values = (F(1), interior1, interior2, end)
    slopes = [y - x for x, y in zip(values, values[1:])]
    if slopes[0] >= slopes[1] >= slopes[2]:
        profiles.append(values)

branches = [0, 0]
for a, b in product(profiles, repeat=2):
    area = integrate_profiles(a, b)
    first = integrate_profiles(depth, a, b)
    tangent = integrate_profiles(a, a, a, b)
    assert 3 * area * tangent > 2 * first
    r = (area - integrate_profiles(base, b)) / integrate_profiles(depth, b)
    assert r >= 0
    if r >= 1:
        branches[0] += 1
        assert tangent >= area and 4 * first <= 3 * area**2
        continue
    branches[1] += 1
    a_star = tuple(1 - u + r*u for u in depth)
    assert integrate_profiles(a_star, b) == area
    first_star = integrate_profiles(depth, a_star, b)
    tangent_star = integrate_profiles(a_star, a_star, a_star, b)
    assert first <= first_star and tangent >= tangent_star
    s = (area - integrate_profiles(a_star, base)) / integrate_profiles(a_star, depth)
    assert s >= 0
    b_star = tuple(1 - u + s*u for u in depth)
    assert integrate_profiles(a_star, b_star) == area
    assert first_star <= integrate_profiles(depth, a_star, b_star)
    assert tangent_star >= integrate_profiles(a_star, a_star, a_star, b_star)
assert min(branches) > 0
print(f"Nonlinear taper controls: {sum(branches)} ordered pairs, "
      f"{branches[0]} Jensen and {branches[1]} two-comparison cases.")

