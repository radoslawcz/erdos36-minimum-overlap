import numpy as np
from scipy.optimize import LinearConstraint, minimize
from search import Model, project

rng = np.random.default_rng(42)
gerr = 0
perr = 0
verr = 0
for n in [8, 17, 28, 40, 67]:
    for _ in range(20):
        h = np.linspace(0.0, 1.0, n) ** 1.4
        h[: n // 4] *= 0.005
        h[-n // 4 :] = 1 - h[-n // 4 :] * 0.005
        h[: n // 5] = 0
        h[-(n // 5) :] = 1
        z = rng.uniform(-0.003, 0.003, n + 1)
        z[0] = z[n] = 0
        x = project(h, z.copy())
        A = np.diff(np.eye(n + 1), axis=0)[:, 1:-1]
        refx = minimize(
            lambda q, z=z: (0.5 * ((q - z[1:-1]) ** 2).sum(), q - z[1:-1]),
            np.zeros(n - 1),
            jac=True,
            constraints=LinearConstraint(A, -h, 1 - h),
            method="SLSQP",
            options={"ftol": 1e-14},
        ).x
        perr = max(perr, max(abs(x[1:-1] - refx)))
        st = np.correlate(h, 1 - h, "full")
        rad = n // 2
        m = Model(h, (st - st.max()) * 2 / n, rad)
        w = rng.random(2 * rad + 1)
        w /= w.sum()
        eta = 0.37
        val, grad, mx, u = m.fun(x, w, eta)
        y = h + np.diff(x)
        s = np.correlate(y, 1 - y, "full")[n - 1 - rad : n + rad] - st.max()
        v = w + s / eta
        low, high = v.max() - 1, v.max()
        for _ in range(60):
            mid = (low + high) / 2
            if np.maximum(v - mid, 0).sum() > 1:
                low = mid
            else:
                high = mid
        vr = np.maximum(v - high, 0)
        direct = s @ vr - 0.5 * eta * ((vr - w) @ (vr - w))
        verr = max(verr, abs(val - direct), max(abs(vr - u / eta)), abs(s.max() - mx))
        d = rng.random(n + 1) - 0.5
        d[0] = d[-1] = 0
        eps = 1e-7
        gerr = max(
            gerr,
            abs(
                (m.fun(x + d * eps, w, eta)[0] - m.fun(x - d * eps, w, eta)[0])
                / (2 * eps)
                - (grad @ d) / eta
            ),
        )
print(
    "100 cases, max abs errors vs SLSQP, direct values or weights, directional finite differences:",
    perr,
    verr,
    gerr,
)
if not (perr < 1e-10 and verr < 1e-10 and gerr < 1e-7):
    raise ValueError("small cases")
print("PASS")
