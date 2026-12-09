"""Shared helpers for analysing CosmoDS / Cobaya MCMC chains.

Every notebook in this folder imports from here, so paths, dataset
definitions and model settings live in one place.

Where the chains are read from
------------------------------
By default chains are read from the ``chains/`` folder at the root of the
repository, laid out as::

    chains/<model>/<model>_<dataset>.1.txt   (plus .2.txt, .updated.yaml, ...)

for example ``chains/lcdm/lcdm_set1_PP_CMB_DESI.1.txt``. This matches the
``output`` prefix you give Cobaya, e.g. ``"output": "chains/lcdm/lcdm_set1_PP_CMB_DESI"``.

If your chains live somewhere else, point to them with an environment
variable instead of editing any code::

    export COSMODS_CHAINS_DIR=/path/to/my/chains

or, inside a notebook, before importing this module::

    import os; os.environ["COSMODS_CHAINS_DIR"] = "/path/to/my/chains"

Figures and tables are written to ``results/<model>/`` at the repository root.
"""

from __future__ import annotations

import os
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from getdist import loadMCSamples, plots

# ============================================================
# Paths
# ============================================================

REPO_ROOT = Path(__file__).resolve().parent.parent
CHAINS_DIR = Path(
    os.environ.get("COSMODS_CHAINS_DIR", REPO_ROOT / "chains")
).expanduser().resolve()
RESULTS_DIR = Path(
    os.environ.get("COSMODS_RESULTS_DIR", REPO_ROOT / "results")
).expanduser().resolve()

# ============================================================
# Datasets
# ============================================================

DATASETS = {
    "set1_PP_CMB_DESI": "Pantheon+ + CMB + DESI DR2",
    "set2_DESY5_CMB_DESI": "DES Y5 + CMB + DESI DR2",
    "set3_CMB_DESI": "CMB + DESI DR2",
}

# Number of data points per probe, used for BIC.
N_PANTHEON_PLUS = 1701
N_DES_Y5 = 1829
N_CMB = 3  # compressed CMB (shift parameters)
N_DESI_DR2 = 13

N_DATA = {
    "set1_PP_CMB_DESI": N_PANTHEON_PLUS + N_CMB + N_DESI_DR2,  # 1717
    "set2_DESY5_CMB_DESI": N_DES_Y5 + N_CMB + N_DESI_DR2,      # 1845
    "set3_CMB_DESI": N_CMB + N_DESI_DR2,                       # 16
}

COLORS = ["red", "blue", "green"]
IGNORE_ROWS = 0.3  # burn-in fraction discarded from each chain

# ============================================================
# Models
# ============================================================
# k = number of *sampled* (free) parameters, used for AIC / BIC.

MODELS = {
    "lcdm": {
        "label": r"$\Lambda$CDM",
        "k": 4,
        "params": ["H0", "Omegab0", "Omegam0", "Ode0", "rd"],
    },
    "cpl": {
        "label": "CPL",
        "k": 5,
        "params": ["H0", "Omegab0", "Omegam0", "Ode0", "wde0"],
    },
    "quintessence": {
        "label": "Quintessence",
        "k": 6,
        "params": [
            "H0", "Omegab0", "Omegam0", "rd",
            "x0", "y0", "lambda0", "Omega_phi0",
            "w_phi0", "theta_s",
        ],
    },
}

LATEX_LABELS = {
    "H0": r"H_0",
    "Omegab0": r"\Omega_{b0}",
    "Omegam0": r"\Omega_{m0}",
    "Ode0": r"\Omega_{\rm DE0}",
    "rd": r"r_{d}",
    "wde0": r"w_{\rm DE0}",
    "x0": r"x_{0}",
    "y0": r"y_{0}",
    "lambda0": r"\lambda_{0}",
    "Omega_phi0": r"\Omega_{\phi 0}",
    "w_phi0": r"w_{\phi 0}",
    "theta_s": r"\theta_{s}",
}

# ============================================================
# Loading chains
# ============================================================


def chain_prefix(model: str, dataset: str) -> Path:
    """Cobaya output prefix for one model + dataset combination."""
    return CHAINS_DIR / model / f"{model}_{dataset}"


def load_model(model: str, datasets=None, settings=None) -> dict:
    """Load the chains of ``model`` for each dataset.

    Returns ``{dataset_key: MCSamples}`` for the datasets whose chains exist.
    Missing datasets are skipped with a warning; if none exist, raises
    ``FileNotFoundError`` with the path that was searched.
    """
    datasets = list(datasets or DATASETS)
    settings = {"ignore_rows": IGNORE_ROWS, **(settings or {})}

    loaded = {}
    for ds in datasets:
        prefix = chain_prefix(model, ds)
        if not Path(str(prefix) + ".1.txt").exists() and not Path(str(prefix) + ".txt").exists():
            warnings.warn(f"No chains for {model} / {ds} at {prefix}.*", stacklevel=2)
            continue
        samples = loadMCSamples(str(prefix), settings=settings)
        apply_latex_labels(samples)
        loaded[ds] = samples

    if not loaded:
        raise FileNotFoundError(
            f"No '{model}' chains found under {CHAINS_DIR / model}.\n"
            f"Expected files like {chain_prefix(model, datasets[0])}.1.txt\n"
            "Put your chains there, or set COSMODS_CHAINS_DIR to the folder "
            "that contains your <model>/ subfolders."
        )
    return loaded


def apply_latex_labels(samples, labels=None) -> None:
    """Replace parameter labels in-place with nicer LaTeX versions."""
    labels = labels or LATEX_LABELS
    for p in samples.paramNames.names:
        if p.name in labels:
            p.label = labels[p.name]


def available_params(samples_by_dataset: dict, params) -> list:
    """Keep only the parameters present in every loaded chain."""
    present = [
        p for p in params
        if all(s.paramNames.parWithName(p) is not None for s in samples_by_dataset.values())
    ]
    missing = [p for p in params if p not in present]
    if missing:
        warnings.warn(f"Skipping parameters not found in the chains: {missing}", stacklevel=2)
    return present


# ============================================================
# Output files
# ============================================================


def output_path(model: str, filename: str) -> Path:
    """Path under results/<model>/, creating the folder if needed."""
    folder = RESULTS_DIR / model
    folder.mkdir(parents=True, exist_ok=True)
    return folder / filename


# ============================================================
# Statistics
# ============================================================


def get_chi2_min(samples) -> float:
    """Minimum chi^2 in a chain, robust to Cobaya / GetDist versions."""
    p = samples.getParams()
    if hasattr(p, "chi2"):
        return float(np.min(p.chi2))
    if hasattr(p, "minusloglike"):
        return 2.0 * float(np.min(p.minusloglike))
    if hasattr(p, "minuslogpost"):
        return 2.0 * float(np.min(p.minuslogpost))
    raise RuntimeError(
        "No chi2-like quantity found in chain. "
        "Inspect with: samples.getParamNames().list()"
    )


def information_criteria(model: str, samples_by_dataset: dict, k=None) -> list:
    """chi2_min, AIC and BIC for each dataset of one model."""
    k = MODELS[model]["k"] if k is None else k
    rows = []
    for ds, s in samples_by_dataset.items():
        chi2 = get_chi2_min(s)
        n = N_DATA[ds]
        rows.append({
            "dataset": ds,
            "label": DATASETS[ds],
            "chi2_min": chi2,
            "AIC": chi2 + 2 * k,
            "BIC": chi2 + k * np.log(n),
        })
    return rows


def print_ic(model: str, rows: list) -> None:
    print(f"\n{MODELS[model]['label']} information criteria (k = {MODELS[model]['k']})")
    print(f"{'Dataset':<30} {'chi2_min':>10} {'AIC':>10} {'BIC':>10}")
    print("-" * 63)
    for r in rows:
        print(f"{r['label']:<30} {r['chi2_min']:10.3f} {r['AIC']:10.3f} {r['BIC']:10.3f}")


def save_ic(model: str, rows: list) -> None:
    """Write results/<model>/<model>_AIC_BIC.txt and .tex."""
    txt = output_path(model, f"{model}_AIC_BIC.txt")
    with open(txt, "w") as f:
        f.write("Dataset\tchi2_min\tAIC\tBIC\n")
        for r in rows:
            f.write(f"{r['label']}\t{r['chi2_min']:.3f}\t{r['AIC']:.3f}\t{r['BIC']:.3f}\n")

    tex = output_path(model, f"{model}_AIC_BIC.tex")
    with open(tex, "w") as f:
        f.write("\\begin{tabular}{lccc}\n\\hline\n")
        f.write("Dataset & $\\chi^2_{\\min}$ & AIC & BIC \\\\\n\\hline\n")
        for r in rows:
            f.write(f"{r['label']} & {r['chi2_min']:.2f} & {r['AIC']:.2f} & {r['BIC']:.2f} \\\\\n")
        f.write("\\hline\n\\end{tabular}\n")
    print(f"Saved {txt} and {tex}")


def print_constraints(samples_by_dataset: dict, params) -> None:
    """Print 68% constraints as inline LaTeX."""
    for ds, s in samples_by_dataset.items():
        print(f"\nParameter constraints for {DATASETS[ds]}:")
        for p in params:
            print(s.getInlineLatex(p, limit=1))


def laplace_log_evidence(samples, priors: dict) -> float:
    """ln(Z) in the Laplace approximation with flat priors.

    ln Z = ln L_max + 0.5 [k ln(2 pi) + ln|Cov|] - ln V_prior

    ``priors`` maps parameter name -> {"min": ..., "max": ...}; parameters
    absent from the chain are ignored.
    """
    names = samples.getParamNames()
    idx, used = [], []
    for p in priors:
        i = names.numberOfName(p)
        if i != -1:
            idx.append(i)
            used.append(p)
    if not idx:
        raise ValueError("None of the prior parameters were found in the chain.")

    log_l_max = -0.5 * get_chi2_min(samples)
    log_v_prior = float(np.sum([np.log(priors[p]["max"] - priors[p]["min"]) for p in used]))
    cov = samples.getCov()[np.ix_(idx, idx)]
    sign, log_det = np.linalg.slogdet(cov)
    if sign <= 0:
        return -np.inf
    return log_l_max + 0.5 * (len(idx) * np.log(2 * np.pi) + log_det) - log_v_prior


def jeffreys_strength(delta_ln_z: float) -> str:
    a = abs(delta_ln_z)
    if a < 1:
        return "Inconclusive"
    if a < 2.5:
        return "Substantial"
    if a < 5:
        return "Strong"
    return "Decisive"


# ============================================================
# Plotting
# ============================================================


def triangle_plot(model: str, samples_by_dataset: dict, params=None,
                  filename=None, legend_fontsize=16, label_fontsize=18):
    """Triangle plot comparing the datasets for one model."""
    params = available_params(samples_by_dataset, params or MODELS[model]["params"])
    samples = list(samples_by_dataset.values())
    labels = [DATASETS[ds] for ds in samples_by_dataset]
    colors = COLORS[: len(samples)]

    g = plots.get_subplot_plotter()
    g.settings.legend_fontsize = legend_fontsize
    g.settings.axes_labelsize = label_fontsize
    g.settings.lab_fontsize = label_fontsize
    g.triangle_plot(
        samples, params, filled=True,
        legend_labels=labels,
        contour_colors=colors,
        line_args=[{"ls": "-", "lw": 2, "color": c} for c in colors],
    )
    if filename:
        out = output_path(model, filename)
        plt.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Saved {out}")
    return g


def annotate_marginal_stats(g, samples_by_dataset: dict, params, fontsize=12) -> None:
    """Write 'param = mean ± 1σ' above each diagonal panel, one line per dataset."""
    samples = list(samples_by_dataset.values())
    for i, p in enumerate(params):
        ax = g.subplots[i, i]
        if ax is None:
            continue
        y = 1.35
        for j, s in enumerate(samples):
            m = s.getMargeStats().parWithName(p)
            err = (m.limits[0].upper - m.limits[0].lower) / 2
            ax.text(0.5, y, rf"${LATEX_LABELS.get(p, p)} = {m.mean:.2f} \pm {err:.2f}$",
                    transform=ax.transAxes, ha="center", va="bottom",
                    fontsize=fontsize, color=COLORS[j], fontweight="bold")
            y -= 0.15
    plt.subplots_adjust(top=0.85, hspace=0.5)
