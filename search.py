"""Cumulative-mass refinement for minimum overlap. Compile prefix.cpp first.

The default numerical settings reproduce the final W8 schedule. For a fresh
continuation omit --prior and --extrap. The proof uses check.py separately.
"""

from __future__ import annotations

import argparse
import ctypes as c
import lzma
import time
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np
from gmpy2 import mpz
from scipy.fft import irfft, next_fast_len, rfft

ROOT = Path(__file__).resolve().parent
D = 1 << 64

lib = c.CDLL(str(ROOT / "prefix.so"))
arr_t = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
lib.project.argtypes = (c.c_int, arr_t, arr_t)
lib.project.restype = c.c_int
lib.simplex.argtypes = (c.c_int, arr_t, c.c_double)
lib.simplex.restype = c.c_double


def project_x(h: np.ndarray, x: np.ndarray) -> np.ndarray:
    if lib.project(len(h), h, x) < 0:
        raise ValueError("Mixed binding constraints in prefix.so")
    return x


def simplex(a: np.ndarray, eta: float) -> float:
    return lib.simplex(len(a), a, eta)


def load_u128_int(path: Path) -> list[int]:
    raw = lzma.decompress(path.read_bytes())
    if len(raw) not in (16 * 876544, 16 * 1753088):
        raise ValueError("unexpected height file size")
    return [int.from_bytes(raw[i : i + 16], "little") for i in range(0, len(raw), 16)]


def exact_profile(a: list[int]) -> list[int]:
    n = len(a)
    if n * D**2 >= (1 << 152):
        raise ValueError("19-byte packing overflow")
    if min(a) < 0 or max(a) > D or 2 * sum(a) != n * D:
        raise ValueError("infeasible heights")
    x = mpz.from_bytes(b"".join(v.to_bytes(19, "little") for v in a), "little")
    y = mpz.from_bytes(
        b"".join((D - v).to_bytes(19, "little") for v in reversed(a)), "little"
    )
    dat = (x * y).to_bytes(19 * (2 * n - 1), "little")
    return [int.from_bytes(dat[i : i + 19], "little") for i in range(0, len(dat), 19)]


def rounded_exact(a: list[int], d: np.ndarray) -> list[int]:
    total = sum(a)
    out = []
    wanted = prefix = 0
    for i, (v, di) in enumerate(zip(a, d, strict=True)):
        wanted += v + round(float(di) * D)
        end = min(total, prefix + D, max(wanted, prefix, total - (len(a) - 1 - i) * D))
        out.append(end - prefix)
        prefix = end
    return out


class ModelX:
    def __init__(
        self, a: list[int], s: list[int], workers: int = 1, radius_frac: float = 0.44
    ):
        self.n = len(a)
        self.den = self.n * D**2 // 2
        self.peak = max(s)
        self.h = np.array(a, dtype=np.float64) / D
        self.r = int(np.ceil(radius_frac * self.n))
        if self.n == 876544 and radius_frac <= 0.44:
            self.m = 1280000
        elif self.n == 1753088 and radius_frac <= 0.44:
            self.m = 2560000
        else:
            self.m = next_fast_len(self.n + self.r, real=True)
        if not (0 < self.r < self.n and self.m >= self.n + self.r):
            raise ValueError("invalid shift window or FFT length")
        self.workers = workers
        self.fh = rfft(self.h, self.m, workers=workers)
        self.fg = rfft(1.0 - self.h, self.m, workers=workers)
        self.base = (
            np.array(
                [v - self.peak for v in s[self.n - 1 - self.r : self.n + self.r]],
                dtype=np.float64,
            )
            / self.den
            * (self.n / 2)
        )
        self.scratch = np.zeros(self.m, dtype=np.float64)

    def fun(self, x: np.ndarray, w: np.ndarray, eta: float):
        m, n, r, wk = self.m, self.n, self.r, self.workers
        fd = rfft(np.diff(x), m, workers=wk)
        u = irfft(
            fd * self.fg.conj() - (self.fh + fd) * fd.conj(),
            m,
            workers=wk,
            overwrite_x=True,
        )
        v = self.base.copy()
        v[:r] += u[-r:]
        v[r:] += u[: r + 1]
        mx = float(v.max())
        v += eta * w
        th = simplex(v, eta)
        value = th + (0.5 / eta) * (float(v @ v) - eta * eta * float(w @ w))
        buf = self.scratch
        buf[-r:] = v[:r]
        buf[: r + 1] = v[r:]
        fw = rfft(buf, m, workers=wk)
        gh = irfft(
            fw * (self.fg - fd) - fw.conj() * (self.fh + fd),
            m,
            workers=wk,
            overwrite_x=True,
        )[:n]
        grad = np.empty(n + 1, dtype=np.float64)
        grad[0] = grad[n] = 0.0
        np.subtract(gh[:-1], gh[1:], out=grad[1:n])
        return value, grad, mx, v


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--prior",
        type=Path,
        default=None,
        help="Prior witness for extrapolation x0 = alpha * cumsum(base - prior)",
    )
    p.add_argument("--extrap", type=float, default=0.0)
    p.add_argument(
        "--subdivide2x",
        action="store_true",
        help="Exact 2x cell subdivision before solving",
    )
    p.add_argument("--softmax-beta", type=float, default=1e13)
    p.add_argument("--tau0", type=float, default=1.2e10)
    p.add_argument("--iters0", type=int, default=2000)
    p.add_argument("--step", type=float, default=0.013)
    p.add_argument("--beta", type=float, default=0.9999)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    if args.extrap and args.prior is None:
        p.error("--extrap requires --prior")
    if args.out.exists():
        p.error("choose a new output file")
    if args.tau0 <= 0 or args.step <= 0 or args.iters0 < 1:
        p.error("use positive temperature parameter, step size and update count")

    a = load_u128_int(args.base)
    if args.subdivide2x:
        if len(a) != 876544:
            p.error("subdivision requires an 876,544-cell base")
        a = [v for v in a for _ in (0, 1)]
        print(f"Subdivided 2x to N={len(a)}", flush=True)
    n = len(a)
    den = n * D**2 // 2
    t_p = time.monotonic()
    s = exact_profile(a)
    print(
        f"Loaded {args.base.name} N={n} profile_time={time.monotonic() - t_p:.1f}s peak={max(s)} ceil24=0.{(max(s) * 10**24 + den - 1) // den:024d}",
        flush=True,
    )

    model = ModelX(a, s, workers=args.workers)
    ov0 = model.base * (2.0 / n)
    z = args.softmax_beta * (ov0 - ov0.max())
    w = np.exp(z)
    w /= w.sum()

    x = np.zeros(n + 1, dtype=np.float64)
    if args.prior is not None and args.extrap != 0.0:
        pr = load_u128_int(args.prior)
        if args.subdivide2x and len(pr) * 2 == n:
            pr = [v for v in pr for _ in (0, 1)]
        if len(pr) != n or max(pr) > D or 2 * sum(pr) != n * D:
            raise ValueError("invalid prior array")
        dh = (np.array(a, dtype=np.float64) - np.array(pr, dtype=np.float64)) / D
        delta = np.r_[0.0, np.cumsum(dh)]
        x = project_x(model.h, args.extrap * delta)
        print(
            f"Applied extrap={args.extrap}: ||x||_2={np.linalg.norm(x):.4e}, ||x||_inf={np.max(np.abs(x)):.4e}",
            flush=True,
        )

    # Geometric schedule scaling eta cleanly with N: tau0 is in units of N^2/(4*eta)
    sched = [(args.tau0, args.iters0)]
    tau = args.tau0
    for mult, it in [
        (5.0, 600),
        (6.0, 420),
        (6.0, 280),
        (7.0, 200),
        (8.0, 150),
        (10.0, 110),
        (15.0, 85),
        (30.0, 65),
        (50.0, 50),
    ]:
        tau *= mult
        if tau >= 5e17:
            sched.append((5e17, 60))
            break
        sched.append((tau, it))
    else:
        sched.append((5e17, 60))

    best_mx = 0.0
    best_x = np.zeros_like(x)
    t0 = time.monotonic()

    for st, (tau, iters) in enumerate(sched, 1):
        eta = n * n / (4.0 * tau)
        trial = x.copy()
        local = float("inf")
        lx = x.copy()
        t_mom = 0
        for k in range(iters + 1):
            v, g, mx, u = model.fun(trial, w, eta)
            if v < local:
                local = v
                lx = trial.copy()
            if k % 100 == 0 or k == iters:
                print(
                    f"S{st:02d} tau={tau:.2e} k={k:4d} t={time.monotonic() - t0:6.1f}s "
                    f"sm={-2 * v / n:+.4e} win={-2 * mx / n:+.4e} |g|={np.linalg.norm(g):.2e} "
                    f"|x|inf={np.max(np.abs(trial)):.2e}",
                    flush=True,
                )
            if k == iters:
                break
            new = project_x(model.h, trial - args.step * g)
            if float((new - x) @ (trial - new)) > 0:
                t_mom = 0
            t_mom += 1
            prev = x
            x = new
            trial = x + min(args.beta, (t_mom - 1) / (t_mom + 2)) * (x - prev)
        x = project_x(model.h, lx)
        v, g, mx, u = model.fun(x, w, eta)
        w = u / eta
        if mx < best_mx:
            best_mx = mx
            best_x = x.copy()
        print(
            f"  >> Accept S{st:02d}: win_gain={-2 * mx / n:+.6e}, best={-2 * best_mx / n:+.6e}, ||w||_2={np.linalg.norm(w):.4e}, ||x||_2={np.linalg.norm(x):.4e}",
            flush=True,
        )

    b = rounded_exact(a, np.diff(best_x))
    s_new = exact_profile(b)
    pk = max(s_new)
    gain_self = Fraction(model.peak - pk, den)
    print(f"\nEXACT PEAK: {pk} (delta={model.peak - pk})", flush=True)
    print(f"EXACT GAIN (over base): {float(gain_self):+.6e}", flush=True)
    print(f"NEW CEIL24: 0.{(pk * 10**24 + den - 1) // den:024d}", flush=True)
    if pk >= model.peak:
        raise SystemExit("No strict improvement. No witness written.")
    raw = b"".join(v.to_bytes(16, "little") for v in b)
    with args.out.open("xb") as f:
        f.write(lzma.compress(raw, preset=2))
    print(f"SAVED {args.out} sha256={sha256(raw).hexdigest()}", flush=True)


if __name__ == "__main__":
    main()
