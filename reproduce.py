"""Rerun the 4,290-iteration continuation and final integer transfer."""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import lzma
from pathlib import Path
import tempfile
import time

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.optimize import minimize

from check import D, ROOT, overlaps, require


def project_simplex(v: np.ndarray) -> np.ndarray:
    """Exact Euclidean projection onto the probability simplex {w >= 0, sum(w) = 1}."""
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[rho - 1] / float(rho)
    return np.maximum(v - theta, 0.0)


def read_heights(path: Path) -> list[int]:
    raw = lzma.decompress(path.read_bytes())
    if not raw or len(raw) % 16:
        raise ValueError("Invalid u128le array")
    a = [int.from_bytes(raw[i:i + 16], "little") for i in range(0, len(raw), 16)]
    if max(a) > D or 2 * sum(a) != len(a) * D:
        raise ValueError("Invalid box or mass")
    return a


def peak_transfer(a: list[int], scores: list[int]) -> tuple[list[int], dict[str, int]]:
    """Try a provable integer descent step at a unique nonzero peak.

    On the feasible segment each lag has partial derivatives in [-D,D].
    A transfer of t units can therefore increase any lag by at most 2*D*t.
    For a nonzero peak lag different from the cell separation, the change
    there is exactly linear. Shrink the step to keep all other lags below
    or at the new peak. Return no move if this sufficient test fails.
    """
    n = len(a)
    if not n or len(scores) != 2 * n - 1:
        raise ValueError("Need one exact score for each signed lag")
    peak = max(scores)
    k = n - 1 - scores.index(peak)
    if not k or scores.count(peak) != 1:
        return a.copy(), {}
    gap = peak - max(v for v in scores if v < peak)

    def gradient(i: int) -> int:
        return (D - a[i + k] if 0 <= i + k < n else 0) - (a[i - k] if 0 <= i - k < n else 0)

    reserve = max(1, gap // (4 * D))
    p = min((i for i in range(n) if D - a[i] >= reserve), key=gradient, default=None)
    q = max((i for i in range(n) if a[i] >= reserve), key=gradient, default=None)
    if p is None or q is None or abs(p - q) == abs(k):
        return a.copy(), {}
    slope = gradient(q) - gradient(p)
    if slope <= 0:
        return a.copy(), {}
    t = min(a[q], D - a[p], gap // (2 * D + slope))
    if not t:
        return a.copy(), {}
    b = a.copy()
    b[p] += t
    b[q] -= t
    return b, dict(recipient=p, donor=q, units=t, slope=slope, gap=gap, peak=peak - t * slope)


def _edges(n: int, max_stride: int) -> tuple[np.ndarray, np.ndarray]:
    """Use every neighbor and one s-spaced chain per dyadic length s.

    At stride 2 use the even cells, at 4 use 1 mod 4, at 8 use 3 mod 8,
    etc. The longer chains are disjoint, so the maximum degree is four.
    """
    if max_stride < 1 or max_stride & (max_stride - 1):
        raise ValueError("max_stride must be a positive power of two")
    left = [np.arange(n - 1)]
    right = [left[0] + 1]
    stride = 2
    while stride <= min(n - 1, max_stride):
        starts = np.arange(stride // 2 - 1, n - stride, stride)
        left.append(starts)
        right.append(starts + stride)
        stride *= 2
    return np.concatenate(left), np.concatenate(right)


def _transfer_edges(h: np.ndarray, max_stride: int, bridge_tol: float) -> tuple[np.ndarray, np.ndarray]:
    """Add at most two incident edges per cell across near-saturated runs."""
    n = len(h)
    left, right = _edges(n, max_stride)
    if bridge_tol:
        if max_stride != 1 or not 0 < bridge_tol < 0.5:
            raise ValueError("Bridges require max_stride=1 and 0 < bridge_tol < 0.5")
        free = np.flatnonzero((h > bridge_tol) & (h < 1 - bridge_tol))
        gaps = np.flatnonzero(np.diff(free) > 1)
        left = np.concatenate((left, free[gaps]))
        right = np.concatenate((right, free[gaps + 1]))
    return left, right


def _available_edges(h: np.ndarray, bridge_tol: float):
    """Split mass only among outgoing edges and headroom only among incoming ones."""
    i, j = _transfer_edges(h, 1, bridge_tol)
    n = len(h)
    up = (h[i] < 1) & (h[j] > 0)
    down = (h[j] < 1) & (h[i] > 0)
    incoming = np.bincount(i[up], minlength=n) + np.bincount(j[down], minlength=n)
    outgoing = np.bincount(j[up], minlength=n) + np.bincount(i[down], minlength=n)
    give = h / np.maximum(outgoing, 1)
    take = (1 - h) / np.maximum(incoming, 1)
    low = -np.minimum(give[i], take[j])
    high = np.minimum(take[i], give[j])
    units = 1e-8 / np.sqrt(j - i)
    keep = high - low > 1e-6 * units
    bounds = np.stack((low[keep], high[keep]), axis=1) / units[keep, None]
    return i[keep], j[keep], units[keep], bounds


def round_displacement(a: list[int], d: np.ndarray) -> list[int]:
    """Project cumulative integer displacements onto feasible prefixes."""
    if len(d) != len(a) or not np.isfinite(d).all():
        raise ValueError("Invalid displacement")
    total = sum(a)
    intended = actual = 0
    out = []
    for i, (x, dx) in enumerate(zip(a, d)):
        intended += x + round(float(dx) * D)
        lower = max(actual, total - D * (len(a) - i - 1))
        target = min(actual + D, total, max(lower, intended))
        out.append(target - actual)
        actual = target
    return out


def adjacent_search(
    a: list[int],
    scores: list[int],
    schedule: list[tuple[float, int]],
    *,
    max_stride: int = 1,
    bridge_tol: float = 0.0,
    prox: bool = False,
    pair_scale: float = 1.0,
    lag_fraction: float = 1.0,
    reallocate: bool = False,
    newton: bool = False,
    checkpoint: Path | None = None,
) -> list[int]:
    """Optimize joint mass transfers, centered at exact lag deficits."""
    n = len(a)
    k = 2 * n - 1
    if not n or len(scores) != k:
        raise ValueError("Need one exact score for each signed lag")
    if newton and not prox:
        raise ValueError("Newton projection requires proximal search")
    if not 0 < lag_fraction <= 1 or not 0 < pair_scale < np.inf:
        raise ValueError("Invalid lag window or pair scale")
    radius = min(n - 1, int(np.ceil(lag_fraction * n)))
    window = slice(n - 1 - radius, n + radius)
    # Circular aliasing cannot reach the retained coefficients: the full
    # product ends at 2*n-2, and the window begins at n-1-radius.
    length = next_fast_len(n + radius, real=True)
    peak = max(scores)
    # Subtract at integer precision before converting the small gaps to floats.
    base = np.array([s - peak for s in scores[window]], dtype=float) * (2 / n / D**2)
    h = np.array(a, dtype=float) / D
    fh = rfft(h, length)
    fg = rfft((1 - h)[::-1], length)
    impulse = np.zeros(n)
    impulse[-1] = 1.0
    phase = rfft(impulse, length)

    # Give each incident edge an equal share of the cell's available mass
    # and headroom. The sqrt(stride) scaling compensates for the longer
    # transfers' larger gradient under spatially varying lag weights.
    if reallocate:
        if pair_scale != 1 or max_stride != 1:
            raise ValueError("Reallocation requires unscaled adjacent and bridge edges")
        z = best_z = np.empty(0)
    else:
        left, right = _transfer_edges(h, max_stride, bridge_tol)
        capacity = 4 if max_stride > 1 or bridge_tol else 2
        units = 1e-8 / np.sqrt(right - left)
        if pair_scale != 1.0:
            units[(left % 2 == 0) & (right == left + 1)] *= pair_scale
        lo = -np.minimum(h[left], 1 - h[right]) / capacity / units
        hi = np.minimum(1 - h[left], h[right]) / capacity / units
        keep = hi - lo > 1e-6
        if not keep.any():
            return a.copy()
        p, q, units = left[keep], right[keep], units[keep]
        bounds = np.stack([lo[keep], hi[keep]], axis=1)
        z = np.zeros(len(p))
        best_z = z.copy()
    best_delta = 0.0
    offset = np.zeros(n) if reallocate else None
    best_d = np.zeros(n) if reallocate else None
    dual = np.zeros_like(base) if prox else None

    def residual(z: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        nonlocal best_z, best_delta, best_d
        flow = z * units
        d = np.bincount(p, weights=flow, minlength=n) - np.bincount(q, weights=flow, minlength=n)
        if offset is not None:
            d += offset
        fd = rfft(d, length)
        fdr = phase * fd.conj()
        # C(h+d)-C(h) = d * rev(1-h) - (h+d) * rev(d).
        y = base + (2 / n) * irfft(fd * fg - (fh + fd) * fdr, length)[window]
        m = y.max()
        if m < best_delta:
            best_delta = m
            if reallocate:
                best_d = d
            else:
                best_z = z.copy()
        return y, fd, fdr

    def objective(z: np.ndarray, tau: float) -> tuple[float, np.ndarray]:
        y, fd, fdr = residual(z)
        if dual is None:
            m = y.max()
            w = np.exp((y - m) * tau)
            s = w.sum()
            value = m + np.log(s) / tau
            w /= s
        else:
            value, w = proximal_max(y, dual, 2 * tau / n, newton=newton)
        if radius == n - 1 and not prox:
            fw = rfft(w, length)
            g = irfft(fw * (fg - fdr).conj(), length)[:n] - irfft(fw * (fh + fd).conj(), length)[:n][::-1]
        else:
            padded = np.zeros(length)
            padded[window] = w
            fw = rfft(padded)
            # Reverse the second term around n-1 in frequency space.
            g = irfft(fw * (fg - fdr).conj() - phase * fw.conj() * (fh + fd), length)[:n]
        return value * 1e14, (g[p] - g[q]) * (2 / n * units * 1e14)

    started = time.monotonic()
    done = 0
    if checkpoint is not None:
        signature = json.dumps([hashlib.sha256(b"".join(x.to_bytes(16, "little") for x in a)).hexdigest(),
                                schedule, max_stride, bridge_tol, prox, pair_scale, lag_fraction, reallocate, newton])
        if checkpoint.exists():
            with np.load(checkpoint, allow_pickle=False) as state:
                if str(state["signature"]) != signature:
                    raise ValueError("Checkpoint source or search options differ")
                done = int(state["done"])
                best_delta = float(state["best_delta"])
                if prox:
                    dual = state["dual"]
                if reallocate:
                    offset, best_d = state["offset"], state["best_d"]
                else:
                    z, best_z = state["z"], state["best_z"]
            print(f"Resuming after {done} stages", flush=True)
    for stage, (tau, iterations) in enumerate(schedule[done:], start=done + 1):
        if offset is not None:
            p, q, units, bounds = _available_edges(np.clip(h + offset, 0, 1), bridge_tol)
            if not len(p):
                break
            z = np.zeros(len(p))
        result = minimize(
            objective, z, args=(tau,), method="L-BFGS-B", jac=True, bounds=bounds,
            options={"maxiter": iterations, "maxcor": 12, "ftol": 0.0, "gtol": 1e-13},
        )
        z = result.x.copy()
        if dual is not None:
            dual = proximal_max(residual(z)[0], dual, 2 * tau / n, newton=newton)[1]
        if offset is not None:
            flow = z * units
            offset += np.bincount(p, weights=flow, minlength=n) - np.bincount(q, weights=flow, minlength=n)
        if checkpoint is not None:
            checkpoint.parent.mkdir(parents=True, exist_ok=True)
            data = dict(offset=offset, best_d=best_d) if reallocate else dict(z=z, best_z=best_z)
            if prox:
                data["dual"] = dual
            with tempfile.NamedTemporaryFile(dir=checkpoint.parent, delete=False) as tmp:
                np.savez(tmp, signature=signature, done=stage, best_delta=best_delta, **data)
            Path(tmp.name).replace(checkpoint)
        print(f"tau={tau:g} iterations={result.nit} estimated gain={-best_delta:.6g} "
              f"edges={len(p)} elapsed={time.monotonic()-started:.1f}", flush=True)

    if best_d is not None:
        return round_displacement(a, best_d)
    b = a.copy()
    for i, j, f, unit in zip(p, q, best_z, units):
        low = -(min(a[i], D - a[j]) // capacity)
        high = min(D - a[i], a[j]) // capacity
        t = max(low, min(high, round(float(f) * unit * D)))
        b[i] += t
        b[j] -= t
    return b


def project_threshold(v: np.ndarray) -> np.ndarray:
    """Solve sum(max(v - t, 0)) = 1 by piecewise-linear Newton steps.

    The derivative is minus the number of positive coordinates. If a
    change of support causes slow convergence, use the sorted projection.
    """
    theta = min(-2.0 / len(v), float(v.max()) - 1.0 / len(v))
    for _ in range(20):
        w = np.maximum(v - theta, 0.0)
        err = float(w.sum()) - 1.0
        if abs(err) <= 2e-14:
            return w
        count = np.count_nonzero(w)
        if not count:
            break
        theta += err / count
    return project_simplex(v)


def proximal_max(y: np.ndarray, dual: np.ndarray, mu: float, *, newton: bool = False) -> tuple[float, np.ndarray]:
    """Simplex envelope of centered scores, with its maximizing weights."""
    m = y.max()
    v = dual + mu * (y - m)
    # max(v) >= 0, so a coordinate below -1 cannot enter the simplex.
    if newton:
        w = project_threshold(v)
    else:
        active = v >= -1
        w = np.zeros_like(v)
        w[active] = project_simplex(v[active])
    diff = w - dual
    return float(w @ y - (diff @ diff) / (2 * mu)), w


def main():
    if (ROOT / "replay.u128le.xz").exists():
        raise SystemExit("Move the existing replay.u128le.xz before rerunning the search.")
    cert = json.loads((ROOT / "certificate.json").read_text())
    path = ROOT / "previous.u128le.xz"
    require(hashlib.sha256(path.read_bytes()).hexdigest() == cert["previous"]["sha256"], "previous file")
    a = read_heights(path)
    scores = overlaps(a)
    for record in [*cert["history"], cert["refined"]]:
        if record["mode"] == "peak-step":
            b, _ = peak_transfer(a, scores)
        else:
            b = adjacent_search(a, scores, record["steps"], bridge_tol=record["bridge_tol"],
                                lag_fraction=record["lag_fraction"], prox=record["prox"],
                                reallocate=record["reallocate"], newton=record["newton"],
                                checkpoint=ROOT / "continuation.npz")
        require(min(b) >= 0 and max(b) <= D and sum(b) == sum(a), "feasibility")
        new = overlaps(b)
        require(max(new) < max(scores), "no strict improvement in this replay")
        a, scores = b, new
        raw = b"".join(v.to_bytes(16,"little") for v in b)
        print(record["mode"], "identical heights", hashlib.sha256(raw).hexdigest() == record["sha256_uncompressed"])
    print("Replayed score", Fraction(2*max(scores), len(a)*D**2))
    with (ROOT / "replay.u128le.xz").open("xb") as file:
        file.write(lzma.compress(raw, preset=2))


if __name__ == "__main__":
    main()
