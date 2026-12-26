"""Recover each directrix from the barycentric isogonal conic, independently."""

import numpy as np

SEED = 9070
DRAWS = 500
PIVOT_CUTOFF = 1e-4
TOLERANCE = 1e-7


def unit(angle):
    return np.array([np.cos(angle), np.sin(angle)])


def triangle(P, O, r):
    """Intersect the two incircle tangents from P with the circumcircle."""
    vertices = [P]
    for sign in (1, -1):
        v = unit(np.arctan2(-P[1], -P[0]) + sign * np.arcsin(r / np.linalg.norm(P)))
        vertices.append(P - 2 * ((P - O) @ v) * v)
    return np.array(vertices)


def directrix(vertices, line_values):
    """Return a unit normal n and offset for the directrix n dot X = offset."""
    # In barycentrics, the line L.u=0 pulls back under isogonal conjugation
    # to sum_i L_i side_i^2 u_j u_k = 0, with i,j,k cyclic.
    sides_sq = ((vertices[[1, 2, 0]] - vertices[[2, 0, 1]]) ** 2).sum(axis=1)
    b, c, f = sides_sq * line_values
    H = np.array([[0, f, c], [f, 0, b], [c, b, 0]]) / 2
    B = np.linalg.inv(np.vstack([vertices.T, np.ones(3)]))
    M = B.T @ H @ B
    values, basis = np.linalg.eigh(M[:2, :2])
    i = np.argmin(abs(values))
    if abs(values[i]) > TOLERANCE * abs(values[1 - i]):
        raise AssertionError("Quadratic part does not have rank one")
    n, transverse = basis[:, i], basis[:, 1 - i]
    M /= values[1 - i]
    # In this basis the conic is y^2 + 2*l*x + 2*p*y + M[2,2] = 0.
    ell = M[:2, 2] @ n
    p = M[:2, 2] @ transverse
    offset = (ell**2 + p**2 - M[2, 2]) / (2 * ell)
    return n, offset


def main():
    rng = np.random.default_rng(SEED)
    errors = []
    for j in range(DRAWS):
        R = rng.uniform(0.25, 10.0)
        d = R * rng.uniform(0, 0.9) if j % 10 else 0
        O = np.array([d, 0.0])  # incenter at the origin
        r = (R**2 - d**2) / (2 * R)
        Q = O + R * unit(rng.uniform(0, 2 * np.pi))
        P = O + R * unit(rng.uniform(0, 2 * np.pi))
        vertices = triangle(P, O, r)
        radial = (Q - O) / R
        line_values = (vertices - Q) @ radial
        # Avoid poorly conditioned images when Q almost coincides with a vertex.
        if np.min(abs(line_values)) < PIVOT_CUTOFF * R:
            continue
        n, offset = directrix(vertices, line_values)
        e = (2 * np.outer(Q, Q) / (Q @ Q) - np.eye(2)) @ radial
        a = (Q @ Q) / (4 * R)
        k = (a + r) ** 2 / (2 * a)
        # Tangency is equivalent to offset*(n dot e) = -k, invariant under n -> -n
        # with simultaneous change of sign of the offset.
        error = abs(offset * (n @ e) / k + 1)
        if not np.isfinite(error) or error >= TOLERANCE:
            raise AssertionError(f"Draw {j} failed with relative error {error}")
        errors.append(error)
    if len(errors) != 495:
        raise AssertionError(f"Unexpected sample count for seed {SEED}: {len(errors)}")
    print(
        f"Seed {SEED} | {DRAWS} draws | {len(errors)} checked | {DRAWS - len(errors)} skipped"
    )
    print(f"Maximum relative discrepancy {max(errors):.6e} (threshold {TOLERANCE:g})")


if __name__ == "__main__":
    main()
