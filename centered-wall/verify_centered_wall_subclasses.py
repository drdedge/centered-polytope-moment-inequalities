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

# Homothetic slices (b = a): direct 5/4 transverse bound on all concave profiles,
# plus exact rational matched (a, a_*) comparison pairs for r >= 1 and r < 1.
hom_branches = [0, 0]
for a in profiles:
    A = integrate_profiles(a, a)
    B = integrate_profiles(depth, a, a)
    J = integrate_profiles(a, a, a, a)
    assert 4 * B <= 5 * A * J
    assert A >= F(1, 3)
    if A >= 1:
        hom_branches[0] += 1
        assert J >= A * A >= A and 4 * B <= 3 * A * A
    else:
        hom_branches[1] += 1

# Exact rational matched (a, a_*) pairs for r in (0, 1) via secant parameterization.
def _seg_B(zstart, dz, p0, p1):
    return dz * (zstart * (p0 * p0 + p0 * p1 + p1 * p1) / 3 + dz * (p0 * p0 + 2 * p0 * p1 + 3 * p1 * p1) / 12)


def _seg_J(dz, p0, p1):
    return dz * (p0**4 + p0**3 * p1 + p0**2 * p1**2 + p0 * p1**3 + p1**4) / 5


secant_count = 0
for r_num in range(1, 20):
    r = F(r_num, 20)
    y0, z0 = (1 + r) / 2, r
    target_A = (1 + r + r * r) / 3
    for m_num in range(-32, 0):
        m = F(m_num, 8)
        L = (4 * y0 + 1 + z0) + m * (y0 + 2 * z0)
        K = 2 + m + m * m
        t = -L / K
        if t <= 0:
            continue
        y, z = y0 + t, z0 + m * t
        if 2 * y - 1 >= z >= 0:
            A_chk = (1 + y + y * y) / 6 + (y * y + y * z + z * z) / 6
            assert A_chk == target_A
            B_val = _seg_B(F(0), F(1, 2), F(1), y) + _seg_B(F(1, 2), F(1, 2), y, z)
            J_val = _seg_J(F(1, 2), F(1), y) + _seg_J(F(1, 2), y, z)
            B_star = (1 + 2 * r + 3 * r * r) / 12
            J_star = (1 + r + r**2 + r**3 + r**4) / 5
            assert B_val <= B_star and J_val >= J_star and 4 * B_val <= 5 * target_A * J_val
            secant_count += 1
assert min(hom_branches) > 0 and secant_count > 50
print(f"Homothetic transverse 5/4 controls: {len(profiles)} profiles "
      f"({hom_branches[0]} r>=1 Jensen, {hom_branches[1]} r<1), plus {secant_count} exact r<1 matched pairs.")

