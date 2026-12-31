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
V120 = Fraction(56799255787614136860970303658413182825152437, DEN)
PR1719 = Fraction(56799255787614136483767077861788385339851811, DEN)
V110 = Fraction(56799255788221671989768112694603709605179744, DEN)
PAN = Fraction(
    6770998930038837487535232105794720657, 17778424443623249800088419431249608704
)
ROOT = Path(__file__).resolve().parent
HEIGHT_HASH = "fe32cdc0f0a4392ca0e7d793dd9f1e25f570a6a70f0777d2bf2a5949b4915397"
CEILING = "0.380854836200926511079917"


def require(ok, label):
    if not ok:
        raise ValueError(label)


def display(q):
    """Match the 62 significant digits in the human-readable certificate fields."""
    with localcontext() as ctx:
        ctx.prec = 62
        return str(Decimal(q.numerator) / Decimal(q.denominator))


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
        "witness", type=Path, nargs="?", default=ROOT / "winner_v4.u128le.xz"
    )
    parser.add_argument("--certificate", type=Path, default=ROOT / "certificate.json")
    parser.add_argument(
        "--gmp",
        action="store_true",
        help="Compare every score with a binary GMP product",
    )
    args = parser.parse_args()
    c = json.loads(args.certificate.read_text())
    require(c["file"] == "winner_v4.u128le.xz", "certificate witness name")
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
    for k in {0, lag, lag2, -lag, -lag2, 1 - N, N - 1}:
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
    require(V120 - q == Fraction(c["exact_gain_over_v1_2_0"]) > 0, "v1.2.0 comparison")
    require(PR1719 - q == Fraction(c["exact_gain_over_pr1719"]) > 0, "PR 1719 comparison")
    require(V110 - q == Fraction(c["exact_gain_over_v1_1_0"]) > 0, "v1.1.0 comparison")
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
    require(PAN - q == Fraction(c["exact_gain_over_pan_leaps"]) > 0, "Leaps comparison")
    require(
        c["decimal"] == display(q)
        and c["rounding_excess"] == display(Fraction(CEILING) - q)
        and c["peak_gap"] == display(Fraction(top - second, DEN)),
        "decimal fields",
    )
    for label in ("v1_2_0", "pr1719", "v1_1_0", "v1_0_0", "pr1664", "sonny", "pan_leaps"):
        require(
            c["gain_over_" + label] == display(Fraction(c["exact_gain_over_" + label])),
            "displayed gain over " + label,
        )
    require(c["verification"] == "PASS", "certificate status")
    print(
        "Signed shifts", len(scores), "peak lag", f"{lag:+d}", "runner-up", f"{lag2:+d}"
    )
    print("Exact score", q)
    print("Upward ceiling", up)
    print("Exact gain over v1.2.0", V120 - q)
    print("PASS")


if __name__ == "__main__":
    main()
