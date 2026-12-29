"""Reconstruct the search output from the winner and compare the integer transfer."""

import json
import lzma
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N = 876544
D = 2**64


def require(test, reason):
    if not test:
        raise ValueError(reason)


def main():
    c = json.loads((ROOT / "certificate.json").read_text())
    m = json.loads((ROOT / "transfer.json").read_text())
    data = lzma.decompress((ROOT / "winner.u128le.xz").read_bytes())
    require(
        len(data) == 16 * N
        and sha256(data).hexdigest() == c["sha256_uncompressed"] == m["height_sha256"],
        "winner",
    )
    a = [int.from_bytes(data[i : i + 16], "little") for i in range(0, len(data), 16)]
    p, q, t, k = m["recipient"], m["donor"], m["units"], m["parent_registry_lag"]
    require(0 <= p < N and 0 <= q < N and p != q and t > 0, "transfer")
    require(k == c["registry_lag"] and k != 0 and abs(k) != abs(p - q), "linear peak")
    a[p] -= t
    a[q] += t
    raw = b"".join(v.to_bytes(16, "little") for v in a)
    require(min(a) >= 0 and max(a) <= D and 2 * sum(a) == N * D, "parent constraints")
    require(
        sha256(raw).hexdigest() == m["parent_height_sha256"]
        and raw
        == lzma.decompress((ROOT / "inputs/search-output.u128le.xz").read_bytes()),
        "parent",
    )

    def grad(i):
        return (D - a[i - k] if 0 <= i - k < N else 0) - (
            a[i + k] if 0 <= i + k < N else 0
        )

    slope = grad(q) - grad(p)
    old = sum(a[i] * (D - a[i - k]) for i in range(max(k, 0), min(N, N + k)))
    new = int(m["new_peak"])
    require(slope == int(m["slope"]) > 0 and old == int(m["parent_peak"]), "slope")
    require(old - slope * t == new == int(c["peak_numerator"]), "new peak")
    require(
        Fraction(old - new, N * D**2 // 2) == Fraction(m["exact_gain"]) > 0,
        "improvement",
    )
    require(m["ceiling"] == c["upper_bound_str_24"], "ceiling")
    print(
        "Transfer and reconstructed heights agree. Use check.py for all final shifts."
    )
    print("PASS")


if __name__ == "__main__":
    main()
