# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; Python 3.11.9, DiNetxify 0.3.4
#
# Goal:
#   Estimate comorbidity and trajectory networks in the HH group, identify Louvain modules, and export 3D layout.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

import os
import itertools
import json
import re
import random
import sys
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

for var in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"]:
    os.environ[var] = "1"
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from DiNetxify import unconditional_logistic as ul, conditional_logistic as cl
from DiNetxify.com_strength import com_rr, com_phi
from DiNetxify.binomial import binomial
from scipy.optimize import minimize, linprog
from DiNetxify.visualization import Plot
from sklearn.metrics import adjusted_rand_score
import networkx as nx

NETWORK_INPUTS = Path("./work/hh_inputs")
NETWORK_TABLES = Path("./work/network")
MAPPING = Path("./data/Phecode_v1_2_UKB_Master_Mapping.csv")
WORKERS = 4
palette = {
    "circulatory system": "#B84E4B",
    "dermatologic": "#00D700",
    "digestive": "#0051FF",
    "endocrine/metabolic": "#35CADF",
    "genitourinary": "#D28EFF",
    "hematopoietic": "#2D6D41",
    "infectious diseases": "#E7A200",
    "injuries & poisonings": "#9A0CAA",
    "mental disorders": "#FF1CBA",
    "musculoskeletal": "#8E6900",
    "neoplasms": "#007D96",
    "neurological": "#EB96A6",
    "respiratory": "#69AE82",
    "sense organs": "#71659E",
    "symptoms": "#FF6100",
    "others": "#719AFB",
}


# ============================================================================
# HELPERS
# ============================================================================


# Benjamini-Hochberg FDR adjustment that preserves NaN entries.
def bh(p):
    v = np.asarray(p, float)
    ok = np.isfinite(v)
    q = np.full(v.shape, np.nan)
    if ok.any():
        q[ok] = multipletests(v[ok], method="fdr_bh")[1]
    return q


# Obtain a starting point for matched models that fail the initial convergence check.
def independent_fit(model):
    g = np.asarray(model.groups)
    order = np.argsort(g, kind="stable")
    group = g[order]
    starts = np.r_[0, np.flatnonzero(group[1:] != group[:-1]) + 1]
    sizes = np.diff(np.r_[starts, len(order)])
    X = model.exog[order]
    case = model.endog[order]
    assert (np.add.reduceat(case, starts) == 1).all()
    # Center covariates within each matched set.
    X = X - np.repeat(np.add.reduceat(X, starts) / sizes[:, None], sizes, axis=0)
    scale = np.sqrt(np.mean(X**2, axis=0))
    if np.any(scale < 1e-12):
        raise ValueError("Matched design contains a predictor with no within-set variation.")
    Z = X / scale
    if np.linalg.matrix_rank(Z) < Z.shape[1]:
        raise ValueError(
            "Rank-deficient within-set design; ordinary conditional parameters are not unique."
        )
    differences = np.repeat(Z[case.astype(bool)], sizes, axis=0) - Z
    differences = differences[~case.astype(bool)]
    # Check for separation in matched sets via linear programming.
    lp = linprog(
        np.zeros(Z.shape[1]),
        A_ub=-np.vstack([differences, differences.sum(axis=0)]),
        b_ub=np.r_[np.zeros(len(differences)), -1.0],
        bounds=(None, None),
        method="highs",
    )
    if lp.success:
        margins = differences @ lp.x
        if margins.min() >= -1e-7 and margins.sum() > 0.99:
            raise ValueError(
                "Certified complete or quasi-separation within matched risk sets; no finite conditional MLE."
            )
    observed = Z.T @ case

    # Exact conditional negative log-likelihood and gradient on the standardized within-set design.
    def nll(beta):
        eta = Z @ beta
        high = np.maximum.reduceat(eta, starts)
        ex = np.exp(eta - np.repeat(high, sizes))
        total = np.add.reduceat(ex, starts)
        w = ex / np.repeat(total, sizes)
        return (float(np.sum(high + np.log(total)) - observed @ beta), Z.T @ w - observed)

    # Exact Hessian of the conditional negative log-likelihood for trust-exact optimization.
    def hess(beta):
        eta = Z @ beta
        ex = np.exp(eta - np.repeat(np.maximum.reduceat(eta, starts), sizes))
        w = ex / np.repeat(np.add.reduceat(ex, starts), sizes)
        wz = Z * w[:, None]
        mu = np.add.reduceat(wz, starts)
        return Z.T @ wz - mu.T @ mu

    ref = minimize(
        nll, np.zeros(Z.shape[1]), jac=True, hess=hess, method="trust-exact", options={"gtol": 1e-8}
    )
    return ref.x / scale


# Wrap DiNetxify's logistic solvers with convergence and separation checks.
def install_solver():
    original_conditional = cl._fit_with_lbfgs_fallback

    def solve(model):
        conditional = hasattr(model, "groups")
        # Skip pairs with an empty 2x2 D1/D2 cell.
        if not conditional:
            counts = np.bincount(
                2 * model.endog.astype(int) + model.exog[:, 0].astype(int), minlength=4
            )
            if np.min(counts) == 0:
                raise ValueError("Empty D1/D2 cell: ordinary logistic MLE is not finite.")
        last = "No solution"
        result = None
        attempts = (
            ["official", "score_refine", "newton_refine"]
            if conditional
            else ["newton", "lbfgs_then_newton"]
        )
        if conditional and os.environ.get("BPV_RECHECK_MATCHED"):
            attempts = ["verified_start"]
        for solver in attempts:
            try:
                if solver == "verified_start":
                    start = independent_fit(model)
                    result = model.fit(method="bfgs", start_params=start, maxiter=150, disp=False)
                elif solver == "newton":
                    result = model.fit(method="newton", disp=False, maxiter=75)
                elif solver == "official":
                    result = original_conditional(model)
                elif solver == "lbfgs_then_newton":
                    start = model.fit(method="lbfgs", maxiter=320, disp=False)
                    result = model.fit(
                        method="newton", start_params=start.params, maxiter=100, disp=False
                    )
                elif solver == "score_refine":
                    if result is None:
                        raise ValueError("No finite starting fit")
                    # Take one damped Newton step before refitting with BFGS.
                    beta = np.asarray(result.params)
                    delta = np.asarray(result.cov_params()) @ model.score(beta)
                    for step in (1, 0.5, 0.25, 0.125, 0.0625):
                        start = beta + step * delta
                        if (
                            np.isfinite(model.loglike(start))
                            and model.loglike(start) >= result.llf - 1e-9
                        ):
                            break
                    result = model.fit(method="bfgs", start_params=start, maxiter=150, disp=False)
                else:
                    result = model.fit(
                        method="newton",
                        start_params=result.params if result is not None else None,
                        maxiter=50,
                        disp=False,
                    )
                vc = np.asarray(result.cov_params())
                score = np.asarray(model.score(result.params))
                norm = float(np.linalg.norm(np.linalg.cholesky(vc).T @ score))
                convergence = getattr(result, "mle_retvals", {}).get("converged", True)
                if (
                    convergence
                    and np.isfinite(result.llf)
                    and np.isfinite(result.bse).all()
                    and np.isfinite(result.params).all()
                    and norm <= 0.01
                ):
                    return result
                last = f"Stationarity/convergence check failed (Newton decrement {norm})"
            except Exception as error:
                last = str(error)
        raise ValueError(last)

    ul._fit_with_lbfgs_fallback = solve
    cl._fit_with_lbfgs_fallback = solve


# ============================================================================
# PHENOTYPE SELECTION AND NESTED PAIRS
# ============================================================================


# Apply phenotype exclusions and flag nested or shared-ICD pairs.
def build_rules():
    inputs, out = NETWORK_INPUTS, NETWORK_TABLES
    out.mkdir(parents=True, exist_ok=True)
    # Excluded Phecode(s) and retained representative(s).
    rules = [
        ("394", "394.2 394.7"),
        ("395", "395.1 395.2"),
        ("425.1", "425"),
        ("426.91", "426.9"),
        ("428.1 428.2", "428"),
        ("443.9", "443"),
        ("459.9", "459"),
        ("681.3 681.5 681.6", "681"),
        ("274", "274.1"),
        ("276", "276.1 276.13 276.5 276.6"),
        ("276.4", "276.41"),
        ("580.14", "580.1"),
        ("585", "585.1 585.3 585.31"),
        ("280.1", "280"),
        ("870.3", "870"),
        ("964", "964.1"),
        ("994", "994.2"),
        ("300.1", "300"),
        ("743 743.11", "743.1"),
        ("165", "165.1"),
        ("350", "350.2"),
        ("480.1 480.11", "480"),
        ("496.2 496.21", "496"),
        ("509.1 509.2", "509"),
        ("512", "512.7"),
        ("519.8", "519"),
    ]
    removed = {v: r for group, r in rules for v in group.split()}
    diseases = pd.read_csv(inputs / "diseases.csv", dtype=str)
    codes = set(diseases.phecode)
    assert set(removed) <= codes and all(
        set(r.split()) <= codes - set(removed) for r in removed.values()
    )
    diseases["retain"] = ~diseases.phecode.isin(removed)
    diseases["representative"] = diseases.phecode.map(removed).fillna(diseases.phecode)
    diseases.to_csv(out / "node_decisions.csv", index=False)
    mapping = pd.read_csv(MAPPING, dtype=str).set_index("phecode").loc[diseases.phecode]
    icds = mapping.ICD10_WHO_UKB_Rollup.fillna("").map(lambda s: set(s.split("|")) - {""})
    desc = mapping.Descendant_Phecodes.fillna("").map(lambda s: set(s.split("|")) - {""})
    rows = []
    for x, y in itertools.combinations(diseases.loc[diseases.retain, "phecode"], 2):
        if y in desc[x] or x in desc[y]:
            rows.append((x, y, "ancestor", True))
        elif icds[x] & icds[y]:
            rows.append((x, y, "partial shared ICD", False))
            assert icds[x] != icds[y]
    pd.DataFrame(rows, columns=["x", "y", "relationship", "block"]).to_csv(
        out / "pair_definitions.csv", index=False
    )


# ============================================================================
# PAIR SCREENING, COMORBIDITY AND TEMPORAL TRAJECTORIES
# ============================================================================


# Run one stage of the network pipeline (screen, com, direction, trajectory, or finish).
def run(checkpoint_dir, shard, workers, phase):
    out = NETWORK_TABLES
    log = str(checkpoint_dir / f"worker_{shard}.log")
    inputs = NETWORK_INPUTS
    df = pd.read_csv(inputs / "participants.csv")
    diseases = pd.read_csv(inputs / "diseases.csv", dtype={"phecode": str})
    codes = diseases.phecode.tolist()
    n = len(df)

    # Read an R binary matrix (column-major order).
    def read(k, dt):
        return np.fromfile(inputs / (k + ".bin"), dtype=dt).reshape((n, len(codes)), order="F")

    T = read("time_days", "float64")
    E = read("event", "uint8")
    assert (df.min_censor_days == df.max_censor_days).all() and np.all(
        T[E.astype(bool)]
        <= np.broadcast_to(df.max_censor_days.values[:, None], T.shape)[E.astype(bool)]
    )
    # Apply node exclusions and blocked nested pairs during screening.
    if phase == "screen":
        decision = pd.read_csv(out / "node_decisions.csv", dtype={"phecode": str})
        excl = set(decision.loc[~decision.retain, "phecode"])
        pairs = pd.read_csv(out / "pair_definitions.csv", dtype={"x": str, "y": str})
        banned = {
            frozenset(v) for v in pairs.loc[pairs.block, ["x", "y"]].itertuples(index=False, name=None)
        }
        # Screen pairs with at least 30 joint events.
        a = read("eligible", "uint8").astype(float)
        e = E.astype(float)
        nmat = a.T @ a
        both = e.T @ e
        margin = e.T @ a
        rows = []
        for i, j in itertools.combinations(range(len(codes)), 2):
            x, y = codes[i], codes[j]
            if x in excl or y in excl or frozenset([x, y]) in banned or both[i, j] < 30:
                continue
            args = (nmat[i, j], both[i, j], margin[i, j], margin[j, i], "multinomial")
            rr, _, pr = com_rr(*args)
            phi, _, pp = com_phi(*args)
            rows.append([x, y, rr, pr, phi, pp])
        screened_pairs = pd.DataFrame(rows, columns=["x", "y", "rr", "p_rr", "phi", "p_phi"])
        screened_pairs["q_rr"] = bh(screened_pairs.p_rr)
        screened_pairs["q_phi"] = bh(screened_pairs.p_phi)
        screened_pairs.to_csv(out / "pair_screening.csv", index=False)
        return
    screened_pairs = pd.read_csv(out / "pair_screening.csv", dtype={"x": str, "y": str}).query(
        "rr>1 and phi>0 and q_rr<0.05 and q_phi<0.05"
    )
    cols = [
        "phecode_d1",
        "phecode_d2",
        "name_disease_pair",
        "N",
        "n",
        "cases",
        "controls",
        "method",
        "describe",
        "covars",
        "zvalues",
        "variance",
        "beta",
        "se",
        "p",
        "aic",
    ]

    # Convert raw DiNetxify model tuples into a standardized CSV table with BH FDR and 95% CIs.
    def model_table(records, kind):
        result = pd.DataFrame(
            [list(v) + [None] * (len(cols) - len(v)) for v in records], columns=cols
        )
        result["q"] = bh(result.p)
        result[kind + "_p_significance"] = result.q < 0.05
        result["OR"] = np.exp(result.beta)
        result["lower_95"] = np.exp(result.beta - 1.959963984540054 * result.se)
        result["upper_95"] = np.exp(result.beta + 1.959963984540054 * result.se)
        lookup = diseases.set_index("phecode")
        for suffix in ("d1", "d2"):
            result["disease_" + suffix] = result["phecode_" + suffix].map(lookup.phenotype)
        keep = [
            "name_disease_pair",
            "phecode_d1",
            "phecode_d2",
            "disease_d1",
            "disease_d2",
            "n",
            "beta",
            "se",
            "p",
            "q",
            kind + "_p_significance",
            "OR",
            "lower_95",
            "upper_95",
        ]
        return result[keep].rename(columns={"beta": kind + "_beta"})

    # Treat diagnoses within 60 days as non-temporal.
    if phase == "direction":
        com = model_table(
            [pd.read_pickle(checkpoint_dir / f"com_{k}.pkl") for k in range(len(screened_pairs))], "comorbidity"
        )
        com.to_csv(out / "comorbidity.csv", index=False)
        dr = []
        for x, y in com.loc[
            com.comorbidity_p_significance, ["phecode_d1", "phecode_d2"]
        ].itertuples(index=False, name=None):
            i, j = codes.index(x), codes.index(y)
            r = (E[:, i] * E[:, j]) > 0
            gap = T[r, j] - T[r, i]
            dr.append(
                binomial(
                    x,
                    y,
                    int((np.abs(gap) <= 60).sum()),
                    int((gap > 60).sum()),
                    int((gap < -60).sum()),
                    True,
                    log,
                )
            )
        directions = pd.DataFrame(
            dr,
            columns=["x", "y", "pair", "nontemporal", "forward", "reverse", "p", "fraction", "CI"],
        )
        directions["q"] = bh(directions.p)
        directions[["x", "y", "nontemporal", "forward", "reverse", "q"]].to_csv(
            out / "temporal_direction.csv", index=False
        )
        return
    install_solver()
    df["start"] = pd.to_datetime(df["index"])
    df["end"] = df.start + pd.to_timedelta(df.max_censor_days, unit="D")
    df["row"] = np.arange(n)
    df["age_match"] = np.floor(df.Age_i0)
    covariates = [
        "Age_i0",
        "Sex",
        "Ethnic_White_i0",
        "Education_College_i0",
        "TownsendDeprivationIndex",
        "SmokingStatus_i0",
        "Alcohol_Heavy_i0",
        "PA_MV_Custom_i0",
        "BMI_i0",
        "Baseline_AntiHypertensive_i0",
        "mean_SBP_0to5y_i0",
        "total_sbp_visits_0to5y_i0",
    ]
    categorical = [c for c in covariates if not pd.api.types.is_numeric_dtype(df[c])]
    X = pd.get_dummies(df[covariates], columns=categorical, drop_first=True, dtype=float)
    assert not X.isna().any().any()
    covariates = list(X)
    df = pd.concat([df[["start", "end", "row", "age_match", "Sex"]], X], axis=1)
    pool = sorted(set(screened_pairs.x) | set(screened_pairs.y))
    idx = [codes.index(c) for c in pool]
    code = np.array(pool)
    hist = read("baseline", "uint8")[:, idx]
    events = E[:, idx]
    elig = read("eligible", "uint8")[:, idx]
    time_days = T[:, idx]
    ineligible = {i: set(code[elig[i] == 0]) for i in range(n)}
    dates = {
        i: dict(zip(
            code[events[i] > 0],
            df.start.iat[i] + pd.to_timedelta(time_days[i, events[i] > 0], unit="D"),
        ))
        for i in range(n)
    }
    param = {"method": "PCN_PCA", "n_PC": 20, "enforce_time_interval": True}

    # Save checkpoint via a temporary file.
    def save(path, obj):
        tmp = path.with_suffix(".tmp")
        pd.to_pickle(obj, tmp)
        tmp.replace(path)

    if phase == "com":
        # Empty dict required by DiNetxify's API; diagnoses come from the design matrix.
        design = pd.concat([df, pd.DataFrame((hist + events) > 0, columns=pool)], axis=1)
        for k, (x, y) in enumerate(zip(screened_pairs.x, screened_pairs.y)):
            f = checkpoint_dir / f"com_{k}.pkl"
            if k % workers != shard:
                continue
            pair_covariates = [
                c for c in covariates
                if not (y == "401" and c.startswith("Baseline_AntiHypertensive"))
            ]
            np.random.seed(100 + k)
            save(
                f,
                ul.logistic_model_wrapper(
                    x, y, design, "row", ineligible, dates, {}, pair_covariates, pool, log, param
                ),
            )
        return
    directions = pd.read_csv(out / "temporal_direction.csv", dtype={"x": str, "y": str}).query("q<.05")
    groups = list(directions.groupby("y"))
    # Fit age- and sex-matched conditional logistic models (finish phase retries failed fits).
    if phase in ("trajectory", "finish"):
        ref = df.start.to_numpy(dtype="datetime64[D]")[:, None]
        dt = np.where(
            hist > 0,
            ref - np.timedelta64(1, "D"),
            np.where(
                events > 0, ref + np.nan_to_num(time_days).astype("timedelta64[D]"), np.datetime64("NaT")
            ),
        )
        design = pd.concat([df, pd.DataFrame(dt, columns=pool)], axis=1)
        for k, (y, target_pairs) in enumerate(groups):
            f = checkpoint_dir / f"traj_{k}.pkl"
            if k % workers != shard:
                continue
            if phase == "finish":
                old = pd.read_pickle(f)
                bad = {r[0] for r in old if len(r) < 16 or not np.isfinite(r[14])}
                if not bad:
                    continue
                target_pairs = target_pairs[target_pairs.x.isin(bad)]
                os.environ["BPV_RECHECK_MATCHED"] = "1"
            pair_covariates = [
                c
                for c in covariates
                if c != "Age_i0"
                and not c.startswith("Sex")
                and not (y == "401" and c.startswith("Baseline_AntiHypertensive"))
            ]
            np.random.seed(2026 + k)
            fitted = cl.logistic_model_wrapper(
                target_pairs.x.tolist(),
                y,
                design,
                "row",
                "start",
                "end",
                ineligible,
                60,
                np.inf,
                dates,
                pair_covariates,
                pool,
                {"Sex": "exact", "age_match": "exact"},
                5,
                np.inf,
                log,
                param,
            )
            if phase == "finish":
                recovered = {r[0]: r for r in fitted}
                assert set(recovered) == bad
                assert all(r[:7] == recovered[r[0]][:7] for r in old if r[0] in bad)
                fitted = [recovered.get(r[0], r) for r in old]
            save(f, fitted)
        if phase != "finish":
            return
    tr = model_table(
        [row for k in range(len(groups)) for row in pd.read_pickle(checkpoint_dir / f"traj_{k}.pkl")],
        "trajectory",
    )
    tr.to_csv(out / "trajectory.csv", index=False)


# ============================================================================
# WEIGHTED LOUVAIN PARTITION AND STABILITY
# ============================================================================


# Avoid collision with DiNetxify's exposure ID (1000).
def plot_keys(codes):
    keys = {x: (10000.0 if x == "1000" else float(x)) for x in codes}
    assert len(set(keys.values())) == len(keys) and 1000 not in keys.values()
    return keys


# Keep Phecodes as text until both ends of each edge can be mapped to plot IDs.
def read_model(name, keys):
    df = pd.read_csv(NETWORK_TABLES / f"{name}.csv", dtype={"phecode_d1": str, "phecode_d2": str})
    for col in ("phecode_d1", "phecode_d2"):
        df[col] = df[col].map(keys)
        assert df[col].notna().all()
    return df.rename(columns={"n": "n_total"})


# Identify weighted Louvain modules via DiNetxify and assess stability across 100 random seeds.
def calculate_modules():
    branch = NETWORK_TABLES
    diseases = pd.read_csv(NETWORK_INPUTS / "diseases.csv", dtype={"phecode": str})
    diseases["system"] = diseases.category.fillna("others").replace({"NULL": "others"})
    assert diseases.system.isin(palette).all()
    E = np.fromfile(NETWORK_INPUTS / "event.bin", dtype="uint8").reshape((-1, len(diseases)), order="F")
    diseases["N_cases_exposed"] = E.sum(axis=0)
    diseases["disease"] = diseases.phenotype
    diseases["primary_entry"] = True
    decision = pd.read_csv(branch / "node_decisions.csv", dtype={"phecode": str})
    diseases = diseases[diseases.phecode.isin(decision.loc[decision.retain, "phecode"])].copy()
    keys = plot_keys(diseases.phecode)
    diseases["plot_key"] = diseases.phecode.map(keys)
    c, t = read_model("comorbidity", keys), read_model("trajectory", keys)
    plot = Plot(
        diseases,
        c,
        t,
        phecode_col="plot_key",
        phewas_significance_col="primary_entry",
        exposure_name="Joint-high BPV",
        SYSTEM=list(palette),
        COLOR=list(palette.values()),
    )
    mods = plot.get_louvain_clusters(max_attempts=100)
    edges = plot._comorbidity
    G = nx.Graph()
    for a, b, w in edges[["phecode_d1", "phecode_d2", "comorbidity_beta"]].itertuples(
        index=False, name=None
    ):
        G.add_edge(a, b, weight=w)
    nodes = list(G)
    best = [{n for n in nodes if mods[n] == k} for k in sorted(set(mods.values()))]
    audit = []
    jacc = []
    for seed in range(100):
        p = nx.community.louvain_communities(G, seed=seed, weight="weight")
        membership = {n: i for i, g in enumerate(p) for n in g}
        labels = np.array([membership[n] for n in nodes])
        audit.append(
            (
                seed,
                nx.community.modularity(G, p, weight="weight"),
                len(p),
                adjusted_rand_score([mods[n] for n in nodes], labels),
            )
        )
        for k, g in zip(sorted(set(mods.values())), best):
            jacc.append((seed, k + 1, max(len(g & h) / len(g | h) for h in p)))
    a = pd.DataFrame(audit, columns=["seed", "Q", "n_modules", "ARI_to_selected"])
    assert np.isclose(a.Q.max(), nx.community.modularity(G, best, weight="weight"))
    a.to_csv(branch / "louvain_100_seeds.csv", index=False)
    j = pd.DataFrame(jacc, columns=["seed", "module", "best_overlap_jaccard"])
    j.to_csv(branch / "module_jaccard.csv", index=False)
    diseases["module"] = diseases.plot_key.map({n: m + 1 for n, m in mods.items()}).astype("Int64")
    diseases["degree"] = diseases.plot_key.map(dict(G.degree())).fillna(0).astype(int)
    diseases["strength"] = diseases.plot_key.map(dict(G.degree(weight="weight"))).fillna(0)
    diseases[["phecode", "phenotype", "system", "module", "degree", "strength", "N_cases_exposed"]].to_csv(
        branch / "module_membership.csv", index=False
    )


# ============================================================================
# 3D NETWORK LAYOUT FOR FIGURE 3 AND FIGURE S3
# ============================================================================


# Export 3D coordinates for Figures 3b and S3 using the saved Louvain modules.
def network_layout():
    r = NETWORK_TABLES
    options = dict(SYSTEM=list(palette), COLOR=list(palette.values()))
    diseases = pd.read_csv(r / "module_membership.csv", dtype={"phecode": str}).rename(
        columns={"phenotype": "disease"}
    )
    hh = pd.read_csv(
        "./work/bpv_group_hr.csv", usecols=["phecode", "comparison", "p"], dtype={"phecode": str}
    ).query("comparison == 'HH vs LL'")
    p_values = diseases.phecode.map(hh.set_index("phecode").p)
    assert p_values.notna().all()
    diseases["phewas_p_significance"] = p_values < 0.05
    keys = plot_keys(diseases.phecode)
    diseases["plot_key"] = diseases.phecode.map(keys)

    saved_modules = {
        row.plot_key: int(row.module) - 1 for row in diseases.dropna(subset=["module"]).itertuples()
    }
    names = {keys[x]: f"{name} ({x})" for x, name in zip(diseases.phecode, diseases.disease)}

    class SavedModulePlot(Plot):
        """Reuse the saved Louvain modules inside DiNetxify's 3D layout."""

        def _Plot__cluster(self, *args, **kwargs):
            self._Plot__apply_cluster(saved_modules)

        def _Plot__prepare_network_data(self, *args, **kwargs):
            super()._Plot__prepare_network_data(*args, **kwargs)
            active = set(self._comorbidity["phecode_d1"]) | set(self._comorbidity["phecode_d2"])
            if active != set(saved_modules):
                raise ValueError("Saved module membership and network edge endpoints differ")
            self._Plot__apply_cluster(saved_modules)
            for key, attrs in self._nodes_attrs.items():
                if key in names:
                    attrs["name"] = self._Plot__split_name(names[key])

    com, traj = read_model("comorbidity", keys), read_model("trajectory", keys)
    p = SavedModulePlot(
        diseases, com, traj, phecode_col="plot_key", exposure_name="Joint-high BPV (HH)", **options
    )
    random.seed(2026)
    np.random.seed(2026)
    # Run the 2D and 3D layout passes in sequence to match DiNetxify's coordinates.
    p._Plot__prepare_network_data("comorbidity_network_plot")
    p._Plot__trajectory_order()
    p._Plot__comorbidity_order()
    p._Plot__make_location_random(180, 35, 40, 1)
    p._Plot__prepare_network_data("three_dimension_plot", require_trajectory=True)
    if not p._Plot__check_node_attrs("order"):
        p._Plot__trajectory_order()
        p._Plot__comorbidity_order()
    p._Plot__make_location_random(180, 35, 40, 1)

    # Keep only sphere centres, radii and line segments for the four projections.
    systems = diseases.set_index("phecode").system.to_dict()
    nodes, segments = [], []
    for trace in p._Plot__plot(1, "black", 0.5):
        if trace.type == "surface":
            code = re.search(r"\(([0-9.]+)\)\s*$", trace.hovertemplate).group(1)
            xyz = [np.asarray(trace[axis]) for axis in "xyz"]
            centre = [float((a.min() + a.max()) / 2) for a in xyz]
            nodes.append(
                dict(
                    phecode=code,
                    centre=centre,
                    radius=float(np.ptp(xyz[2]) / 2),
                    system=systems[code],
                    label=trace.name,
                )
            )
        elif trace.name == "Trajectories":
            coords = np.array([trace.x, trace.y, trace.z], dtype=float).T
            segments = [
                np.r_[a, b].tolist()
                for a, b in zip(coords, coords[1:])
                if np.isfinite(a).all() and np.isfinite(b).all()
            ]
    assert nodes and segments
    layout = dict(nodes=nodes, segments=segments, anchor=list(map(float, p._exposure_location)))
    (r / "network_layout.json").write_text(json.dumps(layout, allow_nan=False), encoding="utf-8")


# ============================================================================
# NETWORK ANALYSIS
# ============================================================================


# Launch one worker subprocess for a given phase and shard.
def partition(folder, phase, shard, workers):
    subprocess.run([sys.executable, __file__, folder, str(shard), str(workers), phase], check=True)


# Run all network stages sequentially so each BH FDR step finishes before the next stage starts.
def main():
    build_rules()
    with TemporaryDirectory() as folder:
        for phase in ("screen", "com", "direction", "trajectory", "finish"):
            workers = WORKERS if phase in ("com", "trajectory") else 1
            with ThreadPoolExecutor(workers) as pool:
                jobs = [pool.submit(partition, folder, phase, i, workers) for i in range(workers)]
                for job in jobs:
                    job.result()
    calculate_modules()
    network_layout()


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    else:
        run(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
