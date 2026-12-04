"""
Global sequence alignment - naive (classic) Needleman-Wunsch design.

Aligns S1 = ATCCGTTAC with S2 = CGAT.

Steps:
  1. Initialise an (n+1) x (m+1) score matrix; first row/column hold cumulative gap penalties.
  2. Fill every cell with  max( diag + s(a,b), up + gap, left + gap ).
  3. Trace back from the bottom-right cell to (0,0) to build the alignment.

Usage:
  python global_alignment.py                       # default sequences and scores
  python global_alignment.py --match 1 --mismatch -1 --gap -2
  python global_alignment.py --s1 GATTACA --s2 GCATGCU
"""

import argparse

DIAG, UP, LEFT = "\\", "|", "-"  


def score(a, b, match, mismatch):
    return match if a == b else mismatch


def needleman_wunsch(s1, s2, match=1, mismatch=-1, gap=0):
    n, m = len(s1), len(s2)

    # 1. Initialisation
    F = [[0] * (m + 1) for _ in range(n + 1)]
    T = [[" "] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = i * gap
        T[i][0] = UP
    for j in range(1, m + 1):
        F[0][j] = j * gap
        T[0][j] = LEFT

    # 2. Fill the matrix
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = F[i - 1][j - 1] + score(s1[i - 1], s2[j - 1], match, mismatch)
            up = F[i - 1][j] + gap
            left = F[i][j - 1] + gap
            best = max(diag, up, left)
            F[i][j] = best
            # tie-break priority: diagonal > up > left
            T[i][j] = DIAG if best == diag else (UP if best == up else LEFT)

    # 3. Traceback
    a1, a2, path = [], [], [(n, m)]
    i, j = n, m
    while i > 0 or j > 0:
        move = T[i][j]
        if move == DIAG:
            a1.append(s1[i - 1]); a2.append(s2[j - 1]); i -= 1; j -= 1
        elif move == UP:
            a1.append(s1[i - 1]); a2.append("-"); i -= 1
        else:
            a1.append("-"); a2.append(s2[j - 1]); j -= 1
        path.append((i, j))

    return F, T, "".join(reversed(a1)), "".join(reversed(a2)), set(path)


def print_matrix(title, M, s1, s2, path=None, width=4):
    print(f"\n{title}")
    header = " " * width + "".rjust(width) + "".join(c.rjust(width) for c in s2)
    print(header)
    rows = " " + s1
    for i, row in enumerate(M):
        cells = []
        for j, v in enumerate(row):
            txt = f"{v}*" if path and (i, j) in path else str(v)
            cells.append(txt.rjust(width))
        print(rows[i].rjust(width) + "".join(cells))


def report(s1, s2, match, mismatch, gap):
    F, T, a1, a2, path = needleman_wunsch(s1, s2, match, mismatch, gap)

    print("=" * 50)
    print(" Global alignment (Needleman-Wunsch, naive design)")
    print("=" * 50)
    print(f"S1 = {s1}   (n = {len(s1)})")
    print(f"S2 = {s2}   (m = {len(s2)})")
    print(f"Scoring: match = {match}, mismatch = {mismatch}, gap = {gap}")

    print_matrix("Score matrix (* = traceback path):", F, s1, s2, path)
    print_matrix("Traceback matrix (\\ diag, | up, - left):", T, s1, s2)

    matches = sum(x == y for x, y in zip(a1, a2))
    gaps = a1.count("-") + a2.count("-")
    mid = "".join("|" if x == y else (" " if "-" in (x, y) else ".") for x, y in zip(a1, a2))

    print("\nAlignment:")
    print("  " + a1)
    print("  " + mid)
    print("  " + a2)
    print(f"\nScore      : {F[-1][-1]}")
    print(f"Length     : {len(a1)}")
    print(f"Matches    : {matches}")
    print(f"Gaps       : {gaps}")
    print(f"Similarity : {matches / len(a1) * 100:.1f}%")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="Needleman-Wunsch global alignment")
    p.add_argument("--s1", default="ATCCGTTAC")
    p.add_argument("--s2", default="CGAT")
    p.add_argument("--match", type=int, default=1)
    p.add_argument("--mismatch", type=int, default=-1)
    p.add_argument("--gap", type=int, default=0)
    args = p.parse_args()
    report(args.s1.upper(), args.s2.upper(), args.match, args.mismatch, args.gap)
