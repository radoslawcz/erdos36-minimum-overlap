"""Reproduce the prefix searches on an 876,544-cell grid. Compile prefix.cpp first."""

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
N = 876544
D = 2**64
DEN = N * D**2 // 2
XEON = 56799255788563721608965941801658503154695884


def require(condition, label):
    if not condition:
        raise ValueError(label)


lib = c.CDLL(str(ROOT / "prefix.so"))
arr = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
lib.project.argtypes = (c.c_int, arr, arr)
lib.project.restype = c.c_int
lib.simplex.argtypes = (c.c_int, arr, c.c_double)
lib.simplex.restype = c.c_double


def project(h, x):
    """Project a cumulative displacement with fixed endpoints."""
    require(len(x) == len(h) + 1 and x.flags.writeable, "prefix size")
    if lib.project(len(h), h, x) < 0:
        raise ValueError("Mixed binding constraints")
    return x


def simplex(a, eta):
    return lib.simplex(len(a), a, eta)


class Model:
    def __init__(self, h, y, radius=None):
        n = self.n = len(h)
        self.h = h
        r = self.r = radius if radius is not None else int(np.ceil(0.44 * n))
        m = self.m = 1280000 if n == 876544 else next_fast_len(n + r, real=True)
        require(m >= n + r and 0 < r < n, "window")
        self.fh = rfft(h, m)
        self.fg = rfft(1 - h, m)
        self.base = y[n - 1 - r : n + r].copy() * (n / 2)
        self.scratch = np.zeros(m)

    def fun(self, x, w, eta):
        """Return envelope value, eta times its gradient, maximum and eta times its dual."""
        # y on signed window, in units of raw overlap sums
        m, n, r = self.m, self.n, self.r
        fd = rfft(np.diff(x), m)
        u = irfft(fd * self.fg.conj() - (self.fh + fd) * fd.conj(), m, overwrite_x=True)
        v = self.base.copy()
        v[:r] += u[-r:]
        v[r:] += u[: r + 1]
        mx = v.max()
        v += eta * w
        th = simplex(v, eta)
        # Maximized value = threshold + (||v||²-eta²||w||²)/(2 eta)
        value = th + 0.5 / eta * (v @ v - eta * eta * (w @ w))
        buf = self.scratch
        buf[-r:] = v[:r]
        buf[: r + 1] = v[r:]
        fw = rfft(buf, m)
        gh = irfft(
            fw * (self.fg - fd) - fw.conj() * (self.fh + fd), m, overwrite_x=True
        )[:n]
        grad = np.empty(n + 1)
        grad[0] = grad[n] = 0
        np.subtract(gh[:-1], gh[1:], out=grad[1:n])
        return value, grad, mx, v


def heights(file, expected):
    raw = lzma.decompress((ROOT / "inputs" / file).read_bytes())
    require(len(raw) == 16 * N and sha256(raw).hexdigest() == expected, "height digest")
    return [int.from_bytes(raw[i : i + 16], "little") for i in range(0, len(raw), 16)]


def profile(a):
    require(
        len(a) == N and 0 <= min(a) and max(a) <= D and 2 * sum(a) == N * D,
        "range or mass",
    )
    require(N * D**2 < 1 << 152, "packing")
    x = mpz.from_bytes(b"".join(v.to_bytes(19, "little") for v in a), "little")
    y = mpz.from_bytes(
        b"".join((D - v).to_bytes(19, "little") for v in reversed(a)), "little"
    )
    dat = (x * y).to_bytes(19 * (2 * N - 1), "little")
    return [int.from_bytes(dat[i : i + 19], "little") for i in range(0, len(dat), 19)]


def rounded(a, d):
    """Round the increments, then clamp prefixes to preserve the feasible remaining mass."""
    total = sum(a)
    out = []
    wanted = prefix = 0
    for i, (v, di) in enumerate(zip(a, d, strict=True)):
        wanted += v + round(float(di) * D)
        end = min(total, prefix + D, max(wanted, prefix, total - (len(a) - 1 - i) * D))
        out.append(end - prefix)
        prefix = end
    return out


# Initial extrapolation, step, momentum cap, (smoothing parameter, updates).
PLANS = {
    "p0": (
        0.0,
        0.026,
        0.989,
        [
            (1e10, 240),
            (5e10, 170),
            (3e11, 145),
            (2e12, 120),
            (2e13, 95),
            (2e14, 70),
            (3e15, 50),
            (5e16, 45),
            (5e17, 30),
        ],
    ),
    "p1": (
        0.0,
        0.009,
        0.9995,
        [
            (6e9, 480),
            (4e10, 290),
            (3e11, 220),
            (2.5e12, 145),
            (2e13, 125),
            (2e14, 85),
            (2e15, 65),
            (3e16, 50),
            (5e17, 44),
        ],
    ),
    "p2": (
        1.35,
        0.011,
        0.9999,
        [
            (4e9, 820),
            (2e10, 550),
            (1e11, 350),
            (6e11, 250),
            (4e12, 220),
            (3e13, 150),
            (2e14, 115),
            (2e15, 90),
            (3e16, 65),
            (5e17, 50),
        ],
    ),
    "p3": (
        2.4,
        0.012,
        0.9999,
        [
            (7.5e9, 1250),
            (3.5e10, 740),
            (1.8e11, 530),
            (9e11, 360),
            (6e12, 220),
            (4e13, 180),
            (3e14, 140),
            (4e15, 100),
            (6e16, 78),
            (5e17, 60),
        ],
    ),
    "p4": (
        0.88,
        0.012,
        0.9999,
        [
            (2.4e10, 1870),
            (1.2e11, 645),
            (7e11, 395),
            (5e12, 265),
            (4e13, 165),
            (3e14, 115),
            (4e15, 90),
            (4e16, 65),
            (5e17, 50),
        ],
    ),
    "p7": (
        1.0,
        0.0105,
        0.9999,
        [
            (3e10, 755),
            (1.6e11, 350),
            (1e12, 220),
            (8e12, 140),
            (7e13, 105),
            (6e14, 85),
            (1.5e16, 65),
            (5e17, 42),
        ],
    ),
    "p6": (
        4.5,
        0.011,
        0.9999,
        [
            (5.5e9, 1420),
            (2.8e10, 635),
            (1.75e11, 435),
            (1.2e12, 285),
            (8e12, 195),
            (6e13, 150),
            (6e14, 110),
            (1e16, 78),
            (5e17, 60),
        ],
    ),
    "p5": (
        2.25,
        0.0115,
        0.9999,
        [
            (9e9, 1080),
            (5e10, 550),
            (2.8e11, 360),
            (1.6e12, 225),
            (1.1e13, 160),
            (8e13, 125),
            (8e14, 90),
            (1.5e16, 65),
            (5e17, 50),
        ],
    ),
}


def prepare(extrapolation, plan="p2"):
    a = heights(
        "replay.u128le.xz",
        "7593eec4b6fcc503f795af91af438a7f8c1787d2920cdfc4bcc358b29bdd5056",
    )
    previous = heights(
        "previous.u128le.xz",
        "b797688bf6d2bf4635edb90db5414c6dbdbcf0bd70237e64169fc4fe2b829fb5",
    )
    s = profile(a)
    require(max(s) == XEON, "baseline")
    h = np.array(a, dtype=float) / D
    y = np.array([v - XEON for v in s], dtype=float) / DEN
    model = Model(h, y)
    delta = np.r_[0, np.cumsum(h - np.array(previous, dtype=float) / D)]
    if plan == "p7":
        prior = heights(
            "p6.u128le.xz",
            "29599957530fbeb956c00c7a3e5dcb8d0324a8c2206fc20a16c6b8d22ff65335",
        )
        # A controlled restart at the rounded winner with a fresh broad envelope.
        delta = np.r_[0, np.cumsum(np.array(prior, dtype=float) / D - h)]
    elif plan in ("p5", "p6"):
        better = heights(
            "p2.u128le.xz",
            "eccaf3c2c6141175e19588b4a3c782963e76fdf6f23f39f9869ef3236b6c7672",
        )
        delta = np.r_[0, np.cumsum(np.array(better, dtype=float) / D - h)]
    x = project(h, extrapolation * delta) if extrapolation else np.zeros(N + 1)
    w = np.load(ROOT / "inputs/dual.npy", allow_pickle=False)
    require(
        sha256(w.tobytes()).hexdigest()
        == "2cb822dcc68c9902829bdd96be103d73e1e6d10bee9cb055230880342c5a05fd"
        and w.shape == (2 * model.r + 1,),
        "dual input",
    )
    return a, model, x, w


def advance(model, x, w, tau, iters, step, beta):
    """One accelerated stage with a gradient restart and a fixed dual centre."""
    h = model.h
    eta = len(h) ** 2 / (4 * tau)
    trial = x.copy()
    local = float("inf")
    t = 0
    for k in range(iters + 1):
        v, g, mx, u = model.fun(trial, w, eta)
        require(
            np.isfinite(v) and np.max(abs(trial)) <= 0.1, "outside local search range"
        )
        if v < local:
            local = v
            lx = trial.copy()
        if k % 100 == 0:
            print(
                "  Update",
                k,
                "smoothed gain",
                -2 * v / len(h),
                "window gain",
                -2 * mx / len(h),
                flush=True,
            )
        if k == iters:
            break
        new = project(h, trial - step * g)
        if (new - x) @ (trial - new) > 0:
            t = 0
        t += 1
        prev = x
        x = new
        trial = x + min(beta, (t - 1) / (t + 2)) * (x - prev)
    # Momentum can leave the feasible set. Reproject before retaining a point.
    x = project(h, lx)
    v, g, mx, u = model.fun(x, w, eta)
    w = u / eta
    y = h + np.diff(x)
    require(np.min(y) >= -1e-12 and np.max(y) <= 1 + 1e-12, "stage feasibility")
    return x, w, mx


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", choices=PLANS)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    require(not args.output.exists(), "choose an unused output path")
    factor, step, beta, schedule = PLANS[args.plan]
    a, model, x, w = prepare(factor, args.plan)
    best = 0.0
    best_x = np.zeros_like(x)
    started = time.monotonic()
    for stage, (tau, iters) in enumerate(schedule, 1):
        x, w, mx = advance(model, x, w, tau, iters, step, beta)
        if mx < best:
            best = mx
            best_x = x.copy()
        print(
            "Stage",
            stage,
            "parameter",
            tau,
            "estimated gain",
            -2 * mx / N,
            "elapsed",
            round(time.monotonic() - started, 1),
            flush=True,
        )
    b = rounded(a, np.diff(best_x))
    peak = max(profile(b))
    require(peak < XEON, "no improvement in full verification")
    data = b"".join(v.to_bytes(16, "little") for v in b)
    with args.output.open("xb") as f:
        f.write(lzma.compress(data, preset=2))
    print("Exact score", Fraction(peak, DEN), "gain", Fraction(XEON - peak, DEN))
    print("Height SHA-256", sha256(data).hexdigest())


if __name__ == "__main__":
    main()
