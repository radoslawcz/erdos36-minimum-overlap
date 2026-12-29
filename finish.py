"""One exact two-cell move. Run on a search result to certify strict descent."""

import argparse
import json
import lzma
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path

from gmpy2 import mpz

N = 876544
D = 1 << 64
DEN = N * D**2 // 2


def require(test, label):
    if not test:
        raise ValueError(label)


def scores(a):
    require(
        len(a) == N and 0 <= min(a) and max(a) <= D and 2 * sum(a) == N * D,
        "feasibility",
    )
    require(N * D**2 < (1 << 152), "coefficient width")
    x = mpz.from_bytes(b"".join(v.to_bytes(19, "little") for v in a), "little")
    y = mpz.from_bytes(
        b"".join((D - v).to_bytes(19, "little") for v in reversed(a)), "little"
    )
    b = (x * y).to_bytes(19 * (2 * N - 1), "little")
    return [int.from_bytes(b[i : i + 19], "little") for i in range(0, len(b), 19)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    require(not args.output.exists(), "choose a new path")
    raw = lzma.decompress(args.source.read_bytes())
    require(len(raw) == 16 * N, "size")
    h = [int.from_bytes(raw[i : i + 16], "little") for i in range(0, len(raw), 16)]
    old = scores(h)
    peak = max(old)
    k = old.index(peak) - N + 1
    require(k and old.count(peak) == 1, "need a unique nonzero peak")
    gap = peak - max(v for v in old if v < peak)

    def gradient(i, lag=k):
        return (D - h[i - lag] if 0 <= i - lag < N else 0) - (
            h[i + lag] if 0 <= i + lag < N else 0
        )

    reserve = max(1, gap // D)
    p = min((i for i in range(N) if D - h[i] >= reserve), key=gradient)
    q = max((i for i in range(N) if h[i] >= reserve), key=gradient)
    slope = gradient(q) - gradient(p)
    require(slope > 0 and abs(p - q) != abs(k), "linear descent")
    t = min(h[q], D - h[p])
    # At any other lag j, the increase relative to the falling peak is
    # (gradient(p,j)-gradient(q,j)+slope)*t + c*t^2. The coupling c is 1
    # for ±(p-q), -2 for 0 and zero otherwise. Drop the negative term.
    for index, value in enumerate(old):
        j = index - N + 1
        if j == k:
            continue
        slack = peak - value
        if slack >= (2 * D + slope) * t:
            continue
        rate = gradient(p, j) - gradient(q, j) + slope
        if abs(j) == abs(p - q):
            t = min(t, (isqrt(rate * rate + 4 * slack) - rate) // 2)
        elif rate > 0:
            t = min(t, slack // rate)
    require(t > 0, "step rounded to zero")
    h[p] += t
    h[q] -= t
    new = scores(h)
    require(max(new) == new[N - 1 + k] == peak - slope * t < peak, "full profile check")
    output = b"".join(v.to_bytes(16, "little") for v in h)
    with args.output.open("xb") as f:
        f.write(lzma.compress(output, preset=2))
    print(
        json.dumps(
            {
                "parent_height_sha256": sha256(raw).hexdigest(),
                "parent_peak": str(peak),
                "parent_registry_lag": k,
                "parent_gap": str(gap),
                "recipient": p,
                "donor": q,
                "units": t,
                "slope": str(slope),
                "new_peak": str(max(new)),
                "height_sha256": sha256(output).hexdigest(),
                "exact_gain": str(Fraction(t * slope, DEN)),
                "ceiling": f"0.{(max(new) * 10**24 + DEN - 1) // DEN:024d}",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
