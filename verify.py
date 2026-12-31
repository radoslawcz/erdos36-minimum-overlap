"""Score a minimum-overlap witness independently, using three exact products.

uv run --no-project --with python-flint --with gmpy2 python -B -O -I verify.py winner_v4.u128le.xz
No release code or certificate is loaded. Expected values are compared only after the calculation.
"""

import argparse
import json
import lzma
import math
from decimal import Decimal, Inexact, Rounded, localcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from flint import fmpz_poly
from gmpy2 import mpz

N = 876544
D = 1 << 64
DEN = N * D**2 // 2


def require(test, why):
    if not test:
        raise ValueError(why)


def dec(q):
    with localcontext() as ctx:
        ctx.prec = 62
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness", type=Path)
    parser.add_argument(
        "--against",
        type=Path,
        help="Optional v1.2.0 array to compare heights",
    )
    args = parser.parse_args()
    blob = args.witness.read_bytes()
    unpack = lzma.LZMADecompressor(memlimit=2**28)
    raw = unpack.decompress(blob, max_length=16 * N + 1)
    require(
        unpack.eof and not unpack.unused_data and len(raw) == 16 * N, "size or encoding"
    )
    a = [int.from_bytes(raw[i : i + 16], "little") for i in range(0, len(raw), 16)]
    require(0 <= min(a) and max(a) <= D and sum(a) * 2 == N * D, "range or mass")
    center = N - 1
    # T(k) and T(-k) have the same quadratic contribution.
    prod = fmpz_poly(a) * fmpz_poly(a[::-1])
    left = right = sum(a)
    s = [0] * (2 * N - 1)
    for r in range(N):
        if r:
            left -= a[r - 1]
            right -= a[-r]
        corr = int(prod[center + r])
        s[center + r] = D * left - corr
        s[center - r] = D * right - corr
    del prod
    require(
        len(s) == 2 * N - 1 and min(s) >= 0 and sum(s) == sum(a) ** 2, "profile sum"
    )
    peak = max(s)
    lag = s.index(peak) - center
    second = max(v for v in s if v < peak)
    runner = s.index(second) - center
    for k in {lag, runner, -lag, 0, 1 - N, N - 1, -runner}:
        v = sum(a[i] * (D - a[i - k]) for i in range(max(k, 0), min(N, N + k)))
        require(s[center + k] == v, f"direct {k}")
    score = Fraction(peak, DEN)
    ceiling = f"0.{(peak * 10**24 + DEN - 1) // DEN:024d}"
    out = {
        "file": args.witness.name,
        "sha256": sha256(blob).hexdigest(),
        "sha256_uncompressed": sha256(raw).hexdigest(),
        "compressed_bytes": len(blob),
        "raw_bytes": len(raw),
        "n": N,
        "scale": str(D),
        "minimum_height": str(min(a)),
        "maximum_height": str(max(a)),
        "sum_heights": str(sum(a)),
        "shifts_checked": len(s),
        "peak_numerator": str(peak),
        "denominator": str(DEN),
        "peak_count": s.count(peak),
        "registry_lag": lag,
        "runner_up_registry_lag": runner,
        "runner_up_numerator": str(second),
        "peak_gap": dec(Fraction(peak - second, DEN)),
        "exact_numerator": str(score.numerator),
        "exact_denominator": str(score.denominator),
        "gcd": math.gcd(peak, DEN),
        "decimal": dec(score),
        "upper_bound_str_24": ceiling,
        "rounding_excess": dec(Fraction(ceiling) - score),
    }
    expected = b"".join(v.to_bytes(19, "little") for v in s)
    out.update(profile_sha256=sha256(expected).hexdigest(), profile_bytes_per_score=19)
    # Exact carry-free product with binary radix and complements.
    require(N * D**2 < (1 << 152), "radix")
    x = mpz.from_bytes(b"".join(v.to_bytes(19, "little") for v in a), "little")
    y = mpz.from_bytes(
        b"".join((D - v).to_bytes(19, "little") for v in reversed(a)), "little"
    )
    require((x * y).to_bytes(len(expected), "little") == expected, "GMP mismatch")
    del expected, x, y
    # Third product, keeping a decimal string with no rounding allowed.
    w = len(str(N * D**2))
    with localcontext() as ctx:
        ctx.prec = ctx.Emax = 2 * N * w
        ctx.traps[Rounded] = ctx.traps[Inexact] = True
        x = Decimal("".join(str(v).zfill(w) for v in reversed(a)))
        y = Decimal("".join(str(D - v).zfill(w) for v in a))
        result = format(x * y, "f").zfill(w * len(s))
    require(
        len(result) == w * len(s)
        and all(
            v == int(result[i * w : (i + 1) * w]) for i, v in enumerate(reversed(s))
        ),
        "decimal mismatch",
    )
    out["methods"] = [
        "FLINT integer autocorrelation and boundary sums",
        "GMP product radix 2^152",
        "reverse decimal product radix 10^45",
        "direct sums at selected lags",
    ]
    old = Fraction(56799255788564259279236802986375297300130569, DEN)
    sonny = Fraction(56799255788760764613371915641828979862316933, DEN)
    pr = Fraction(
        3549953486797547330958593052922258197551109,
        9321014594698346391188757246770994848202752,
    )
    v110 = Fraction(
        1774976743381927249680253521706365925161867,
        4660507297349173195594378623385497424101376,
    )
    pan = Fraction(
        6770998930038837487535232105794720657, 17778424443623249800088419431249608704
    )
    v120 = Fraction(56799255787614136860970303658413182825152437, DEN)
    pr1719 = Fraction(56799255787614136483767077861788385339851811, DEN)
    for label, q in [
        ("v1_2_0", v120),
        ("pr1719", pr1719),
        ("v1_1_0", v110),
        ("v1_0_0", old),
        ("pr1664", pr),
        ("sonny", sonny),
        ("pan_leaps", pan),
    ]:
        out["exact_gain_over_" + label] = str(q - score)
        out["gain_over_" + label] = dec(q - score)
    require(score < pr1719 < v120, "comparison with PR 1719 and v1.2.0")
    require(score <= Fraction(ceiling) < score + Fraction(1, 10**24), "rounding")
    if args.against:
        baseline = lzma.decompress(args.against.read_bytes())
        require(
            sha256(baseline).hexdigest()
            == "9245aa6c63ed9611c1eac9ac9391200e2559cde64d61192521fdc26d786fec14",
            "baseline",
        )
        diff = [
            abs(v - int.from_bytes(baseline[16 * i : 16 * i + 16], "little"))
            for i, v in enumerate(a)
        ]
        out["changed_cells_vs_v1_2_0"] = N - diff.count(0)
        out["max_abs_height_change"] = dec(Fraction(max(diff), D))
        out["integrated_L1_change"] = dec(Fraction(2 * sum(diff), N * D))
    out["verification"] = "PASS"
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
