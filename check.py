"""Standard-library verification of the full signed maximum from a local certificate."""

import argparse
import json
import lzma
from decimal import Decimal, Inexact, Rounded, localcontext
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path

N = 876544
D = 1 << 64
DEN = N * D**2 // 2
XEON = Fraction(56799255788563721608965941801658503154695884, DEN)
ROOT = Path(__file__).resolve().parent
HEIGHT_HASH = "d6a716757940571136b4610cfef1f5fc218dbc58bd56ba69fce99be2fdcfe466"
CEILING = "0.380854836208819468663874"


def require(ok, label):
    if not ok:
        raise ValueError(label)


def binary_check(h, scores):
    """Multiply in the opposite direction and compare 19-byte blocks."""
    from gmpy2 import mpz

    require(N * D**2 < 1 << 152, "insufficient binary radix")
    x = mpz.from_bytes(
        b"".join(v.to_bytes(19, "little") for v in reversed(h)), "little"
    )
    y = mpz.from_bytes(b"".join((D - v).to_bytes(19, "little") for v in h), "little")
    data = (x * y).to_bytes(19 * len(scores), "little")
    for j, score in enumerate(reversed(scores)):
        if int.from_bytes(data[19 * j : 19 * (j + 1)], "little") != score:
            raise ValueError(f"GMP mismatch at lag {N - 1 - j}")
    print("GMP agrees at every signed shift")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "witness", type=Path, nargs="?", default=ROOT / "winner.u128le.xz"
    )
    parser.add_argument("--certificate", type=Path, default=ROOT / "certificate.json")
    parser.add_argument(
        "--gmp",
        action="store_true",
        help="Compare every score with a binary GMP product",
    )
    args = parser.parse_args()
    c = json.loads(args.certificate.read_text())
    blob = args.witness.read_bytes()
    require(
        sha256(blob).hexdigest() == c["sha256"] and len(blob) == c["compressed_bytes"],
        "packed file",
    )
    dec = lzma.LZMADecompressor(memlimit=2**28)
    raw = dec.decompress(blob, max_length=N * 16 + 1)
    require(
        dec.eof and not dec.unused_data and len(raw) == 16 * N == c["raw_bytes"],
        "encoding",
    )
    require(
        sha256(raw).hexdigest() == c["sha256_uncompressed"] == HEIGHT_HASH,
        "height hash",
    )
    h = [int.from_bytes(raw[i : i + 16], "little") for i in range(0, len(raw), 16)]
    require(c["n"] == N and int(c["scale"]) == D, "grid")
    require(0 <= min(h) and max(h) <= D and 2 * sum(h) == N * D, "range or mass")
    require(
        min(h) == int(c["minimum_height"])
        and max(h) == int(c["maximum_height"])
        and sum(h) == int(c["sum_heights"]),
        "height statistics",
    )

    # Interpret fixed-width blocks as digits in radix 10^w. Each coefficient
    # is bounded by ND^2, so the exact product has no carry between blocks.
    w = len(str(N * D**2))
    with localcontext() as ctx:
        ctx.prec = ctx.Emax = 2 * N * w
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        a = Decimal("".join(str(v).zfill(w) for v in h))
        b = Decimal("".join(str(D - v).zfill(w) for v in reversed(h)))
        s = format(a * b, "f").zfill((2 * N - 1) * w)
    require(len(s) == (2 * N - 1) * w, "product length")
    scores = [int(s[i : i + w]) for i in range(0, len(s), w)]
    require(
        len(scores) == c["shifts_checked"] == 2 * N - 1 and sum(scores) == sum(h) ** 2,
        "score sum",
    )
    digest = sha256()
    for v in scores:
        digest.update(v.to_bytes(19, "little"))
    require(
        c["profile_bytes_per_score"] == 19
        and digest.hexdigest() == c["profile_sha256"],
        "all shifts",
    )
    if args.gmp:
        binary_check(h, scores)
    top = max(scores)
    lag = scores.index(top) - N + 1
    second = max(v for v in scores if v < top)
    lag2 = scores.index(second) - N + 1
    require(
        top == int(c["peak_numerator"])
        and lag == c["registry_lag"]
        and scores.count(top) == c["peak_count"] == 1,
        "peak",
    )
    require(
        second == int(c["runner_up_numerator"]) and lag2 == c["runner_up_registry_lag"],
        "runner",
    )
    for k in {0, lag, lag2, -lag, 1 - N, N - 1}:
        v = sum(h[i] * (D - h[i - k]) for i in range(max(k, 0), min(N, N + k)))
        require(v == scores[N - 1 + k], f"direct sum at {k}")
    q = Fraction(top, DEN)
    require(
        DEN == int(c["denominator"])
        and gcd(top, DEN) == c["gcd"]
        and q.numerator == int(c["exact_numerator"])
        and q.denominator == int(c["exact_denominator"]),
        "fraction",
    )
    up = f"0.{(top * 10**24 + DEN - 1) // DEN:024d}"
    require(
        up == c["upper_bound_str_24"] == CEILING and q < Fraction(CEILING), "ceiling"
    )
    require(XEON - q == Fraction(c["exact_gain_over_xeon"]) > 0, "Xeon comparison")
    require(
        Fraction(56799255788564259279236802986375297300130569, DEN) - q
        == Fraction(c["exact_gain_over_v1_0_0"])
        > 0,
        "release comparison",
    )
    require(
        Fraction(56799255788760764613371915641828979862316933, DEN) - q
        == Fraction(c["exact_gain_over_sonny"])
        > 0,
        "Sonny comparison",
    )
    require(
        Fraction(
            3549953486797547330958593052922258197551109,
            9321014594698346391188757246770994848202752,
        )
        - q
        == Fraction(c["exact_gain_over_pr1664"])
        > 0,
        "PR 1664 comparison",
    )
    print(
        "Signed shifts", len(scores), "peak lag", f"{lag:+d}", "runner-up", f"{lag2:+d}"
    )
    print("Exact score", q)
    print("Upward ceiling", up)
    print("Exact gain over Xeon", XEON - q)
    print("PASS")


if __name__ == "__main__":
    main()
