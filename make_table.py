"""Reproduce the exact finite-tree table for Section 8 of Version 2.

Run python3 make_table.py alongside check_endpoint.py. This regenerates
tree_moments.csv in the script directory using only the standard library.
Read the fraction columns as text to avoid spreadsheet date conversion.
Each row uses the full scale rho = g/(6n), so delta varies with n.
The ratio_squared column is Y**2/X**3. All quantities are dimensionless.
"""

import csv
from fractions import Fraction as Q
from pathlib import Path

from check_endpoint import family


def compute_row(n):
    g = Q(1, 2)
    rho = g / (6*n)
    # Evaluate physical conductivities before checking the closed forms.
    X, Y = family(n, g, scale=Q(1))
    delta = X / g
    V = Y / g - delta**2
    ratio_squared = Y**2 / X**3

    assert X == 3*n*(n-1)*rho**2
    assert Y == n*(n-1)*(2*n-1)*rho**3
    assert delta == g*(n-1)/(12*n)
    assert V == g**2*(n**2-1)/(432*n**2)
    assert ratio_squared == Q(4, 27) + Q(1, 27*n*(n-1))
    return n, g, rho, X, Y, delta, V, ratio_squared


def main():
    rows = [compute_row(n) for n in range(2, 23)]
    assert rows[0][-1] == Q(1, 6)
    assert all(x[-1] > y[-1] > Q(4, 27) for x, y in zip(rows, rows[1:]))
    path = Path(__file__).with_name("tree_moments.csv")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["n", "g", "rho", "X", "Y", "delta", "V", "ratio_squared"])
        writer.writerows(rows)
    print("Verified and wrote", len(rows), "rows to", path.name)


if __name__ == "__main__":
    main()
