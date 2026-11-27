"""Finite-s rational matrix factorization for the two axis germs in check_series.py.

No angular field equations or radial Taylor coefficients enter this calculation.
All functions use the current mpmath precision. The independent variable y is
rho*tau/(2*s). The two axes are treated by analytic limits in the calling test.
"""

from mpmath import mp


def north_axis(s):
    return 5 * (s + 4) / (6 * s**2 + 17 * s + 20), 2 * s / (3 - s)


def south_axis(s):
    return 5 * (4 - s) / (20 + 7 * s - 6 * s**2), 2 * s / (3 + 5 * s)


def matrix_norm(matrix):
    return max(abs(value) for value in matrix)


def numerator(w, s):
    # D(w) times the scaled M. Only the upper-right entry also has a pole at 0.
    h_num = 6 * w**2 + 17 * w + 20
    diag = 5 * (w + 4) * (3 - w) + 2 * w * h_num
    return mp.matrix([[diag, -2 * s * h_num * (3 - w) / w],
                      [-20 * w**2 * (w + 4) / s, diag]])


def at_pole(w, s):
    """Residue and finite part of C_s M(w) C_s^-1 in the w variable."""
    if w == 0:
        return (mp.matrix([[0, -2 * s], [0, 0]]),
                mp.matrix([[1, -2 * s * (mp.mpf(2)/3 + mp.mpf(3)/5)], [0, 1]]))
    derivative = -36 * w**2 - 78 * w - 45
    second = -72 * w - 78
    raw = numerator(w, s)
    raw_prime = mp.matrix(2)
    for i in range(2):
        for j in range(2):
            raw_prime[i, j] = mp.diff(lambda v: numerator(v, s)[i, j], w)
    return raw / derivative, raw_prime / derivative - raw * second / (2 * derivative**2)


def rational_factor(s, x):
    """Solve two four-by-four linear systems, imposing both pole cancellations."""
    z = (1 - x) / 2
    d = z * (1 - z)
    if not 0 < z < 1 or not s > 0:
        raise ValueError("rational_factor requires positive s and an open polar interval")
    roots = mp.polyroots([-12, -39, -45, 60], maxsteps=150)
    poles, residues, finite, kernel, rows = [], [], [], [], []
    for w in [mp.mpf(0), *roots]:
        if w == 0:
            pole = 1 - z             # the RN p root belongs to X
        else:
            center = x - w / s
            gap = mp.sqrt(center**2 + 4 * d)
            # The large solution continues the root escaping to infinity at s=0.
            # This inequality keeps the two moduli separated along the radial path.
            if abs(w)/s - abs(x) <= 2 * mp.sqrt(d):
                raise ValueError("radial continuation needs explicit root tracking")
            pole = max(((center + gap)/2, (center - gap)/2), key=abs)
        first_w = -s * (1 + d / pole**2)
        second_w = 2 * s * d / pole**3
        aw, bw = at_pole(w, s)
        residue = aw / first_w
        regular = bw - aw * second_w / (2 * first_w**2)
        row = max(range(2), key=lambda i: max(abs(residue[i, j]) for j in range(2)))
        null = mp.matrix([-residue[row, 1], residue[row, 0]])
        poles.append(pole)
        residues.append(residue)
        finite.append(regular)
        kernel.append(null / matrix_norm(null))
        rows.append(row)

    count = len(poles)
    lhs = mp.matrix(count)
    rhs = mp.matrix(count, 2)
    for i, (pole, row) in enumerate(zip(poles, rows)):
        for j, outer in enumerate(poles):
            constant = 1/outer
            if i != j:
                constant += 1/(pole - outer)
            lhs[i, j] = constant * (residues[i] * kernel[j])[row]
        lhs[i, i] += (finite[i] * kernel[i])[row]
        for k in range(2):
            rhs[i, k] = -residues[i][row, k]
    columns = [mp.lu_solve(lhs, rhs[:, k]) for k in range(2)]
    amplitudes = [kernel[i] * mp.matrix([[columns[0][i], columns[1][i]]])
                  for i in range(count)]

    # Check both rows of BOTH declared principal parts, including the unused row.
    defect = mp.mpf(0)
    z_infty = mp.eye(2)
    for j, pole in enumerate(poles):
        z_infty += amplitudes[j] / pole
    for i, pole in enumerate(poles):
        z_reg = z_infty.copy()
        for j, other in enumerate(poles):
            if j != i:
                z_reg += amplitudes[j] / (pole - other)
        defect = max(defect, matrix_norm(residues[i] * amplitudes[i]),
                     matrix_norm(residues[i] * z_reg + finite[i] * amplitudes[i]))
    # Both ends of the spectral sphere have w=infinity for 0<z<1.
    monodromy_infty = mp.matrix([[-1, 0], [mp.mpf(5)/(3*s), -1]])
    field = monodromy_infty * z_infty
    defect = max(defect, abs(mp.det(field)-1), abs(field[0, 0]-field[1, 1]))
    u = -(1 + field[0, 0]) / field[0, 1]
    v = -field[1, 0] / (1 + field[0, 0])
    return u, v, max(defect, abs(mp.im(u)), abs(mp.im(v)))
