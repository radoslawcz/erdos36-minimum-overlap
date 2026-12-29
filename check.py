"""Recompute all three witnesses using only the standard library, optionally also GMP."""
import argparse
from decimal import Decimal, Inexact, Rounded, localcontext
from fractions import Fraction
from hashlib import sha256
import json
import lzma
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N, D = 876544, 1 << 64
DEN = N * D * D // 2
SOURCE_HASH = "f83e5084ecb25a77eb8e3d6a6d34d236244bdc6bdacf0f1ea3bed269c326f0b1"
SOURCE_PROFILE = "40653551e31e2f22ec7d136662e654c258f4d577da9b592999342fbc6b63e141"
SOURCE_M = 56799255788760764613371915641828979862316933
WINNER_HASH = "12ac3285faff05c783063b5c72e46df29486c1ce072ed546e60597f3d1d14503"
WINNER_CEILING = "0.380854836211116611895897"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def overlaps(a):
    # The coefficient at index N-1+k is sum_i a[i]*(D-a[i-k]).
    # Base 10^w exceeds every coefficient. Each factor uses at most N*w
    # digits. A product computed at double that precision is exact.
    w = len(str(N * D**2))
    with localcontext() as ctx:
        ctx.prec = ctx.Emax = 2 * N * w
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        x = Decimal("".join(str(v).zfill(w) for v in a))
        y = Decimal("".join(str(D - v).zfill(w) for v in reversed(a)))
        product = format(x * y, "f").zfill((2 * N - 1) * w)
    require(len(product) == (2 * N - 1) * w, "wrong product length")
    return [int(product[i:i + w]) for i in range(0, len(product), w)]


def binary_check(a, scores):
    # Reverse the lag order and use a different backend and radix.
    from gmpy2 import mpz
    require(N * D**2 < 1 << 152, "insufficient binary radix")
    x = mpz.from_bytes(b"".join(v.to_bytes(19, "little") for v in reversed(a)), "little")
    y = mpz.from_bytes(b"".join((D - v).to_bytes(19, "little") for v in a), "little")
    blob = (x * y).to_bytes(19 * len(scores), "little")
    for j, score in enumerate(reversed(scores)):
        if int.from_bytes(blob[19*j:19*j+19], "little") != score:
            raise ValueError(f"GMP mismatch at registry lag {N-1-j}")


def direct(a, k):
    return sum(a[i] * (D - a[i - k]) for i in range(max(0, k), min(N, N + k)))


def two_cell_proof(a, peak, runner):
    # This proves a separate smaller improvement from the original seed.
    p, q, t, k = 331667, 179884, 440784, -203731
    def gradient(i):
        return (D - a[i-k] if 0 <= i-k < N else 0) - (a[i+k] if 0 <= i+k < N else 0)
    slope = gradient(q) - gradient(p)
    require(slope == 36671564923355752729 and abs(p-q) != abs(k), "linear slope")
    require(min(a[q], D - a[p]) >= t, "transfer infeasible")
    require(t == (peak-runner) // (2*D + slope), "transfer size")
    # Along the segment all partial derivatives lie in [-D,D].
    # Each nonpeak lag is at most runner + 2*D*t after this step.
    a[p] += t
    a[q] -= t
    improved = direct(a, k)
    require(runner + 2*D*t <= improved == peak - slope*t < peak, "descent proof")
    print("Two-cell control passed", Fraction(improved, DEN))


def check_last_step(a, spec, before):
    """Recover the pre-transfer heights and verify the integer change at the peak."""
    move = spec["transfer"]
    p, q, t = move["recipient"], move["donor"], move["units"]
    k = spec["registry_lag"]
    require(0 <= p < N and 0 <= q < N and p != q and t > 0, "last transfer")
    require(k == before["registry_lag"] and k != 0 and abs(k) != abs(p-q), "linear peak")
    b = a.copy()
    b[p] -= t
    b[q] += t
    require(0 <= b[p] and b[q] <= D, "pre-transfer box")
    raw = b"".join(v.to_bytes(16, "little") for v in b)
    require(sha256(raw).hexdigest() == before["sha256_uncompressed"], "pre-transfer heights")
    peak = int(spec["peak_numerator"])
    require(direct(b, k) == int(before["peak_numerator"]) == peak + t * move["slope"], "last shift")
    require(Fraction(t * move["slope"], DEN) == Fraction(spec["gain_from_last_stage"]), "last gain")


def check(name, spec, raw_hash, gmp, source=False, before=None):
    blob = (ROOT / name).read_bytes()
    require(sha256(blob).hexdigest() == spec["sha256"], "compressed SHA-256")
    raw = lzma.decompress(blob)
    require(sha256(raw).hexdigest() == spec["sha256_uncompressed"] == raw_hash, "height SHA-256")
    require(len(raw) == N * 16 and spec["n"] == N and int(spec["scale"]) == D, "encoding")
    a = [int.from_bytes(raw[i:i + 16], "little") for i in range(0, len(raw), 16)]
    require(0 <= min(a) and max(a) <= D and 2 * sum(a) == N * D, "box or mass")
    if before is not None:
        check_last_step(a, spec, before)
    scores = overlaps(a)
    require(len(scores) == spec["shifts_checked"] == 2 * N - 1, "lag count")
    require(sum(scores) == sum(a)**2, "coefficient sum")
    digest = sha256()
    for v in scores:
        digest.update(v.to_bytes(19, "little"))
    require(digest.hexdigest() == spec["profile_sha256"], "all-lag digest")
    if gmp:
        binary_check(a, scores)
    peak = max(scores)
    k = scores.index(peak) - N + 1
    require(scores.count(peak) == 1 == spec["peak_count"] and k == spec["registry_lag"], "peak position")
    runner = max(v for v in scores if v < peak)
    k2 = scores.index(runner) - N + 1
    require(runner == int(spec["runner_up_numerator"]) and k2 == spec["runner_up_registry_lag"], "runner-up")
    require(peak == int(spec["peak_numerator"]), "peak")
    for lag in (k, k2, -k, 0, N-1, 1-N):
        require(direct(a, lag) == scores[N-1+lag], f"direct sum {lag}")
    value = Fraction(peak, DEN)
    require(value == Fraction(int(spec["exact_numerator"]), int(spec["exact_denominator"])), "ratio")
    ceiling = Fraction(spec["upper_bound_str_24"])
    require(ceiling - Fraction(1, 10**24) < value <= ceiling, "upward rounding")
    print(f"{name}  N={N}  shifts={len(scores)}  registry lag={k}  upper={spec['upper_bound_str_24']}")
    if source:
        require(digest.hexdigest() == SOURCE_PROFILE and peak == SOURCE_M and k == -203731, "source")
        two_cell_proof(a, peak, runner)
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmp", action="store_true", help="Compare every coefficient with a binary GMP product")
    args = parser.parse_args()
    cert = json.loads((ROOT / "certificate.json").read_text())
    old = check("sonny.u128le.xz", cert["source"], SOURCE_HASH, args.gmp, source=True)
    previous = check("previous.u128le.xz", cert["previous"], "b797688bf6d2bf4635edb90db5414c6dbdbcf0bd70237e64169fc4fe2b829fb5", args.gmp)
    new = check("refined.u128le.xz", cert["refined"], WINNER_HASH, args.gmp, before=cert["history"][-1])
    require(old - new == Fraction(cert["gain_exact"]) > 0, "gain")
    require(cert["refined"]["upper_bound_str_24"] == WINNER_CEILING, "claimed ceiling")
    require(previous - new == Fraction(cert['gain_over_previous']) > 0, "gain over previous")
    cutoff = old - Fraction(1, 10**12)
    cap = (cutoff * DEN) // 1
    require(cutoff == Fraction(cert["target_cutoff_exact"]), "cutoff")
    require(cap == int(cert["target_peak_cap"]), "integer cutoff")
    met = int(cert["refined"]["peak_numerator"]) <= cap
    require(met == cert["target_met"] == (new <= cutoff), "threshold verdict")
    require(cutoff - new == Fraction(cert["excess_over_goal"]), "threshold margin")
    require(new - Fraction('0.3808548362') == Fraction(cert["remaining_to_decimal_target"]), "decimal gap")
    require(met, "minimum gain over Sonny")
    print("Gain of at least 1e-12 over Sonny", met)
    comparison = Fraction(3549953486797547330958593052922258197551109, 9321014594698346391188757246770994848202752)
    require(comparison == Fraction(cert["comparison_pr1664"]["score"]), "PR 1664 score")
    require(comparison - new == Fraction(cert["comparison_pr1664"]["gain"]) >= Fraction(1, 10**12), "PR 1664 comparison")
    print("Improvement over the published fraction in PR 1664", comparison - new)
    print("Exact upper bound", new)
    print("Exact improvement", old - new)
    print("PASS")


if __name__ == "__main__":
    main()
