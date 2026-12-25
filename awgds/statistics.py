"""Compute family bootstrap intervals and the Abnormal Duplication Index."""

from dataclasses import dataclass

import numpy as np

from .io import InputError, LOG, open_text, tsv_writer
from .report import ADI_TABLES


def bootstrap_counts(matrix, replicates, rng):
    n, n_branches = matrix.shape
    draws = np.empty((replicates, n_branches))
    probabilities = np.full(n, 1/n)
    for i in range(0, replicates, 512):
        stop = min(i+512, replicates)
        weights = rng.multinomial(n, probabilities, size=stop-i)
        draws[i:stop] = weights.astype(float) @ matrix
        if i == 0 or stop == replicates or stop % 4096 == 0:
            LOG.info("Family bootstrap: %s/%s replicates", f"{stop:,}", f"{replicates:,}")
    return draws


def q_linear(a, p, axis=None):
    return np.quantile(a, p, axis=axis, method="linear")


def safe_ratio(value, background):
    return value/background if background > 0 else None


@dataclass
class Assessment:
    rank: int
    name: str
    adi: float | None
    percent: float | None
    global_ratio: float | None
    local_ratio: float | None
    recommended: bool | None


def assess(matrix, tree, branch_lengths, bootstrap, seed, folder):
    names = tree.scored
    n_families, n_branches = matrix.shape
    lengths = branch_lengths.values
    if len(lengths) != n_branches or not np.isfinite(lengths).all() or (lengths <= 0).any():
        raise InputError("Invalid species-tree branch lengths.")
    counts = bootstrap_counts(matrix, bootstrap, np.random.default_rng(seed))
    densities = (1000 / n_families) * counts / lengths
    lower, median, upper = q_linear(densities, [.025, .5, .975], axis=0)
    unit = f"families_per_1000_per_{branch_lengths.unit}"
    b_index = {b: i for i, b in enumerate(names)}
    direct, two = tree.neighbor_sets()
    components = {}
    with open_text(folder / ADI_TABLES["density"], "w") as stream:
        table = tsv_writer(stream, ("node", "source", "density_unit", "branch_length",
                                    "density_median", "density_low95", "density_high95",
                                    "global_background", "neighbor_background", "global_ratio",
                                    "neighbor_ratio", "direct_neighbors", "two_step_neighbors_used"))
        for i, b in enumerate(names):
            global_bg = float(q_linear(np.delete(upper, i), .75))
            neighbors = sorted(direct[b], key=b_index.get)
            second = sorted(two[b], key=b_index.get) if len(neighbors) == 1 else []
            local_bg = float(np.median([upper[b_index[x]] for x in neighbors])) if neighbors else 0.
            if second:
                local_bg = max(local_bg, float(np.median([upper[b_index[x]] for x in second])))
            global_ratio = safe_ratio(float(lower[i]), global_bg)
            local_ratio = safe_ratio(float(lower[i]), local_bg)
            valid = [ratio for ratio in (global_ratio, local_ratio) if ratio is not None]
            components[b] = max(valid, default=None), global_ratio, local_ratio
            table.writerow((b, branch_lengths.name, unit, fmt(lengths[i]), fmt(median[i]),
                            fmt(lower[i]), fmt(upper[i]), fmt(global_bg), fmt(local_bg),
                            fmt(global_ratio), fmt(local_ratio), ",".join(neighbors), ",".join(second)))

    finite = [vals[0] for vals in components.values() if vals[0] is not None]
    if finite:
        low, high = min(finite), max(finite)
        q1, q3 = map(float, q_linear(finite, [.25, .75]))
    else:
        low = high = q1 = q3 = None
    fence = q3 + 1.5*(q3-q1) if finite else None
    if fence is None:
        LOG.warning("No branch has a finite ADI. No recommendation cutoff can be estimated.")
    ranking = sorted(names, key=lambda b: (components[b][0] is None,
                                            -(components[b][0] or 0), b_index[b]))
    rows, previous, rank = [], object(), None
    for i,b in enumerate(ranking, 1):
        adi,g,l = components[b]
        if adi != previous:
            rank = i
            previous = adi
        percent = percent_value(adi,low,high)
        rows.append(Assessment(rank,b,adi,percent,g,l,
                               adi > fence if adi is not None and fence is not None else None))
    columns = ("rank", "node", "parent", "density_unit", "branch_length", "density_median",
               "density_low95", "density_high95", "adi_cutoff",
               "adi_raw", "adi_percent", "recommended", "global_ratio", "neighbor_ratio", "left_species", "right_species")
    scores = []
    for r in rows:
        flag = {True: "yes", False: "no", None: "NA"}[r.recommended]
        i = b_index[r.name]
        branch = tree.branches[r.name]
        values = (r.rank if r.adi is not None else "NA", r.name, tree.parent[r.name], unit,
                  fmt(lengths[i]), fmt(median[i]), fmt(lower[i]), fmt(upper[i]), fmt(fence),
                  fmt(r.adi), fmt(r.percent), flag, fmt(r.global_ratio), fmt(r.local_ratio),
                  ",".join(branch.left), ",".join(branch.right))
        scores.append(dict(zip(columns, values, strict=True)))

    threshold_pct = percent_value(fence,low,high)
    brief = {
        "branches": n_branches, "branches_with_finite_adi": len(finite), "family_count": n_families,
        "branch_length_source": branch_lengths.source, "bootstrap_replicates": bootstrap, "seed": seed,
        "adi_min": low, "adi_max": high, "q1": q1, "q3": q3,
        "iqr": q3-q1 if q1 is not None else None, "upper_fence": fence,
        "upper_fence_percent": threshold_pct,
        "recommended": [r.name for r in rows if r.recommended],
        "rule": "Recommend when unrounded ADI > Q3 + 1.5 * (Q3 - Q1), linear quantiles.",
    }
    LOG.info("ADI upper fence: %s. Recommended branches: %s", fmt(fence),
             ", ".join(brief["recommended"]) or "none")
    return brief, columns, scores


def percent_value(score, low, high):
    if score is None or low is None:
        return None
    if low == high:
        return 0. if score == low else None
    return 100*(score-low)/(high-low)


def fmt(x):
    return "NA" if x is None else format(float(x), ".12g")

