from __future__ import annotations
from dataclasses import dataclass
from typing import List, Tuple, Dict

@dataclass
class AlignmentResult:
    score: int
    aligned_x: str
    aligned_y: str


def score_pair(a: str, b: str, match: int, mismatch: int) -> int:
    return match if a == b else mismatch


def needleman_wunsch(x: str, y: str, match: int = 1, mismatch: int = -1, gap: int = -1) -> AlignmentResult:
    m, n = len(x), len(y)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    tb = [[None] * (n + 1) for _ in range(m + 1)]

    for i in range(1, m + 1):
        dp[i][0] = i * gap
        tb[i][0] = 'U'
    for j in range(1, n + 1):
        dp[0][j] = j * gap
        tb[0][j] = 'L'

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = dp[i - 1][j - 1] + score_pair(x[i - 1], y[j - 1], match, mismatch)
            up = dp[i - 1][j] + gap
            left = dp[i][j - 1] + gap
            best = max(diag, up, left)
            dp[i][j] = best
            if best == diag:
                tb[i][j] = 'D'
            elif best == up:
                tb[i][j] = 'U'
            else:
                tb[i][j] = 'L'

    aligned_x, aligned_y = [], []
    i, j = m, n
    while i > 0 or j > 0:
        move = tb[i][j]
        if move == 'D':
            aligned_x.append(x[i - 1])
            aligned_y.append(y[j - 1])
            i -= 1
            j -= 1
        elif move == 'U':
            aligned_x.append(x[i - 1])
            aligned_y.append('-')
            i -= 1
        else:
            aligned_x.append('-')
            aligned_y.append(y[j - 1])
            j -= 1

    return AlignmentResult(dp[m][n], ''.join(reversed(aligned_x)), ''.join(reversed(aligned_y)))


def nw_last_row(x: str, y: str, match: int = 1, mismatch: int = -1, gap: int = -1) -> List[int]:
    """Return the last DP row for global alignment of x against y using linear space."""
    prev = [j * gap for j in range(len(y) + 1)]
    for i, cx in enumerate(x, start=1):
        curr = [i * gap] + [0] * len(y)
        for j, cy in enumerate(y, start=1):
            diag = prev[j - 1] + score_pair(cx, cy, match, mismatch)
            up = prev[j] + gap
            left = curr[j - 1] + gap
            curr[j] = max(diag, up, left)
        prev = curr
    return prev


def hirschberg(x: str, y: str, match: int = 1, mismatch: int = -1, gap: int = -1) -> AlignmentResult:
    ax, ay = _hirschberg_rec(x, y, match, mismatch, gap)
    return AlignmentResult(alignment_score(ax, ay, match, mismatch, gap), ax, ay)


def _hirschberg_rec(x: str, y: str, match: int, mismatch: int, gap: int) -> Tuple[str, str]:
    m, n = len(x), len(y)
    if m == 0:
        return '-' * n, y
    if n == 0:
        return x, '-' * m
    if m == 1 or n == 1:
        res = needleman_wunsch(x, y, match, mismatch, gap)
        return res.aligned_x, res.aligned_y

    xmid = m // 2
    score_l = nw_last_row(x[:xmid], y, match, mismatch, gap)
    score_r = nw_last_row(x[xmid:][::-1], y[::-1], match, mismatch, gap)

    split = 0
    best = None
    for j in range(n + 1):
        val = score_l[j] + score_r[n - j]
        if best is None or val > best:
            best = val
            split = j

    left_x, left_y = _hirschberg_rec(x[:xmid], y[:split], match, mismatch, gap)
    right_x, right_y = _hirschberg_rec(x[xmid:], y[split:], match, mismatch, gap)
    return left_x + right_x, left_y + right_y


def alignment_score(ax: str, ay: str, match: int = 1, mismatch: int = -1, gap: int = -1) -> int:
    score = 0
    for a, b in zip(ax, ay):
        if a == '-' or b == '-':
            score += gap
        else:
            score += score_pair(a, b, match, mismatch)
    return score


def is_valid_alignment(ax: str, ay: str, original_x: str, original_y: str) -> bool:
    return ax.replace('-', '') == original_x and ay.replace('-', '') == original_y and len(ax) == len(ay)
