import json
import sys
import warnings
from pathlib import Path

import numpy as np
from input_data import ASYMS, VOLS, load
from scipy import stats

GROUP_NAMES = {1: "FOG+", 2: "FOG−", 3: "Control"}
NBOOT = 10000
SEED = 20261213


def ancova(data, col, icv=True):
    keys = [col, "GROUP", "SEX", "AGE"] + (["ICV"] if icv else [])
    a = np.array([[r[k] for k in keys] for r in data], float)
    if not np.isfinite(a).all():
        raise ValueError("Incomplete input for " + col)
    raw, g, sex, age = a[:, :4].T
    y = stats.rankdata(raw, method="average")
    X = [
        np.ones(len(y)),
        (g == 2).astype(float),
        (g == 3).astype(float),
        (sex == 2).astype(float),
        (age - age.mean()) / age.std(),
    ]
    if icv:
        v = a[:, 4]
        X.append((v - v.mean()) / v.std())
    X = np.column_stack(X)
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    assert rank == X.shape[1]
    residual = y - X @ beta
    df = len(y) - rank
    sse = float(residual @ residual)
    mse = sse / df
    cov = mse * np.linalg.inv(X.T @ X)
    Xr = np.delete(X, [1, 2], axis=1)
    br = np.linalg.lstsq(Xr, y, rcond=None)[0]
    sr = float(np.sum((y - Xr @ br) ** 2))
    ssg = sr - sse
    f = ssg / 2 / mse
    eta = ssg / (ssg + sse)
    # Independently check nested-model F against the Wald test of both group coefficients.
    w = float(beta[1:3] @ np.linalg.solve(cov[1:3, 1:3], beta[1:3]) / 2)
    assert np.isclose(f, w, rtol=1e-9, atol=1e-9)
    contrasts = []
    tcrit = stats.t.ppf(1 - 0.05 / (2 * 3), df)
    for i, j in [(1, 2), (1, 3), (2, 3)]:
        c = np.zeros(rank)
        if i > 1:
            c[i - 1] += 1
        if j > 1:
            c[j - 1] -= 1
        diff = float(c @ beta)
        se = float(np.sqrt(c @ cov @ c))
        lo = diff - tcrit * se
        hi = diff + tcrit * se
        p = min(1.0, 3 * 2 * stats.t.sf(abs(diff / se), df))
        contrasts.append(
            {
                "comparison": GROUP_NAMES[i] + " - " + GROUP_NAMES[j],
                "difference": diff,
                "se": se,
                "lower": lo,
                "upper": hi,
                "p_bonferroni": float(p),
            }
        )
    if not np.isclose(
        contrasts[0]["difference"] + contrasts[2]["difference"], contrasts[1]["difference"]
    ):
        raise ArithmeticError("Inconsistent contrasts for " + col)
    return {
        "n": len(y),
        "n_by_group": [int(np.sum(g == i)) for i in [1, 2, 3]],
        "df_error": int(df),
        "F": float(f),
        "p_omnibus": float(stats.f.sf(f, 2, df)),
        "eta_partial": float(eta),
        "raw_means": [float(raw[g == i].mean()) for i in [1, 2, 3]],
        "raw_sd": [float(raw[g == i].std(ddof=1)) for i in [1, 2, 3]],
        "contrasts": contrasts,
    }


def partial_spearman(x, y, c1, c2, axis=-1):
    ranks = [stats.rankdata(v, axis=axis, method="average") for v in (x, y, c1, c2)]
    x, y, a, b = [v - np.mean(v, axis=axis, keepdims=True) for v in ranks]
    dot = lambda u, v: np.sum(u * v, axis=axis, keepdims=True)
    aa, ab, bb = dot(a, a), dot(a, b), dot(b, b)
    det = aa * bb - ab * ab
    with np.errstate(divide="ignore", invalid="ignore"):

        def resid(v):
            av, bv = dot(a, v), dot(b, v)
            ba = (av * bb - bv * ab) / det
            bc = (bv * aa - av * ab) / det
            return v - ba * a - bc * b

        rx, ry = resid(x), resid(y)
        rho = dot(rx, ry) / np.sqrt(dot(rx, rx) * dot(ry, ry))
    return np.squeeze(rho, axis=axis)


def corr_ci(data, col, seed):
    a = np.array(
        [[r[col], r["FOG DEGREE"], r["AGE"], r["ICV"]] for r in data if r["GROUP"] == 1], float
    )
    if not np.isfinite(a).all():
        raise ValueError("Incomplete input for " + col)
    n = len(a)
    rho = float(partial_spearman(*a.T))
    # Independent point-estimate check using ordinary least-squares residuals of ranks.
    rk = np.column_stack([stats.rankdata(a[:, i]) for i in range(4)])
    C = np.column_stack([np.ones(n), rk[:, 2:]])
    res = rk[:, :2] - C @ np.linalg.lstsq(C, rk[:, :2], rcond=None)[0]
    check = float(np.corrcoef(res.T)[0, 1])
    assert np.isclose(rho, check, atol=1e-12)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        boot = stats.bootstrap(
            tuple(a.T),
            partial_spearman,
            paired=True,
            vectorized=True,
            n_resamples=NBOOT,
            batch=500,
            confidence_level=0.95,
            method="BCa",
            random_state=np.random.RandomState(seed),
        )
    valid = int(np.isfinite(boot.bootstrap_distribution).sum())
    lo, hi = float(boot.confidence_interval.low), float(boot.confidence_interval.high)
    if valid != NBOOT or not np.isfinite([lo, hi]).all():
        raise ValueError("Invalid bootstrap distribution for " + col + ": " + str(valid))
    assert -1 <= lo <= hi <= 1
    # Two-sided t approximation, controlling for age and ICV.
    df = n - 2 - 2
    p = (
        0.0
        if abs(rho) >= 1.0
        else float(2 * stats.t.sf(abs(rho) * np.sqrt(df / (1 - rho * rho)), df))
    )
    return {
        "n": n,
        "rho": rho,
        "lower": lo,
        "upper": hi,
        "bootstrap_se": float(boot.standard_error),
        "B": NBOOT,
        "valid_B": valid,
        "seed": seed,
        "method": "BCa paired bootstrap; ranks recomputed per resample",
        "p_verification": p,
        "warnings": [str(w.message) for w in caught],
    }


def bh(values):
    if not all(np.isfinite(v) and 0 <= v <= 1 for v in values):
        raise ValueError("Invalid P value")
    m = len(values)
    order = sorted(range(m), key=values.__getitem__)
    result = [None] * m
    running = 1.0
    for rank in range(m, 0, -1):
        index = order[rank - 1]
        running = min(running, m * values[index] / rank)
        result[index] = running
    return result


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python analysis.py INPUT.csv")
    all_rows, checksum = load()
    rows = [r for r in all_rows if r["GROUP"] == 1]
    specs = VOLS + [("LI", "LI")]
    assert len(specs) == 20
    results = []
    for index, (label, column) in enumerate(specs):
        r = corr_ci(rows, column, SEED + index)
        a = np.array([[row[k] for k in (column, "FOG DEGREE", "AGE", "ICV")] for row in rows])
        assert r["n"] == len(rows)
        ranks = stats.rankdata(a, axis=0)
        inverse = np.linalg.inv(np.corrcoef(ranks.T))
        independently_checked = -inverse[0, 1] / np.sqrt(inverse[0, 0] * inverse[1, 1])
        assert np.isclose(r["rho"], independently_checked, atol=1e-11)
        kendall = stats.kendalltau(a[:, 0], a[:, 1], variant="b", alternative="two-sided")
        r.update(
            measure=label,
            source_column=column,
            p=r.pop("p_verification"),
            df=len(a) - 4,
            kendall_tau=float(kendall.correlation),
            kendall_p=float(kendall.pvalue),
        )
        results.append(r)
        print("Checked", index + 1, "of", len(specs), label, flush=True)

    for r, q, kq in zip(
        results, bh([r["p"] for r in results]), bh([r["kendall_p"] for r in results])
    ):
        r.update(
            q=float(q),
            significant=bool(q < 0.05),
            kendall_q=float(kq),
            kendall_significant=bool(kq < 0.05),
        )
        assert r["lower"] <= r["upper"] and -1 <= r["lower"] <= r["upper"] <= 1

    def models(items, vol):
        values = [
            dict(ancova(all_rows, key, vol), measure=name, label=name, column=key)
            for name, key in items
        ]
        for r, q in zip(values, bh([r["p_omnibus"] for r in values])):
            r["q_bh"] = q
        return {"results": values}

    # Supplementary check of the raw intracranial volume comparison in Table 1.
    icv_groups = [[r["ICV"] for r in all_rows if r["GROUP"] == i] for i in (1, 2, 3)]
    icv_test = stats.f_oneway(*icv_groups)
    icv_check = {
        "method": "one-way ANOVA of ICV (verification)",
        "df": [2, len(all_rows) - 3],
        "F": float(icv_test.statistic),
        "p": float(icv_test.pvalue),
    }
    report = dict(
        schema="braincomms-2",
        digest=checksum,
        icv_check=icv_check,
        volumes=models(VOLS, True),
        asymmetry=models(ASYMS, False),
        correlation={"results": results},
    )
    report["synthetic_demo"] = (
        all_rows[0]["synthetic_demo"] or Path(sys.argv[1]).name.lower() == "synthetic.csv"
    )
    payload = json.dumps(report, indent=2, allow_nan=False)
    Path("models.json").write_text(payload, encoding="utf8")
