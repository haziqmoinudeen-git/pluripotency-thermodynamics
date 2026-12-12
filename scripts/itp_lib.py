"""itp_lib -- reusable analysis library for the information-thermodynamics-
of-pluripotency project.

Modules
-------
io          : GEO matrix / series-matrix loading, platform annotation
net         : OmniPath network construction, sparse signalling entropy
programs    : gene-set loading, programme scoring, lineage information
turnover    : exponential decay fitting from ActD / 4sU time courses
thermo      : Landauer floor, ATP accounting, two-state record model
plot        : consistent publication style

All functions are pure (no hidden global state) and documented with units.
"""
from __future__ import annotations

import gzip
import io
import json
import math
import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, "cache")
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")
REPORTS = os.path.join(ROOT, "reports")
CONFIGS = os.path.join(ROOT, "configs")
for _d in (CACHE, RESULTS, FIGURES, REPORTS, CONFIGS):
    os.makedirs(_d, exist_ok=True)

_LOG2 = np.log(2.0)


# --------------------------------------------------------------------------
# io
# --------------------------------------------------------------------------
def read_series_matrix(path: str) -> tuple[pd.DataFrame, dict]:
    """Parse a GEO series matrix file.

    Returns (expression DataFrame [probes x samples], metadata dict with
    'titles', 'source', 'platform' and per-sample characteristics).
    """
    meta: dict[str, list[str]] = {}
    rows = []
    header = None
    in_table = False
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Sample_title"):
                meta["titles"] = [s.strip('"') for s in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta["source"] = [s.strip('"') for s in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                meta["gsm"] = [s.strip('"') for s in line.split("\t")[1:]]
            elif line.startswith("!Sample_platform_id"):
                meta["platform"] = line.split("\t")[1].strip().strip('"')
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [s.strip('"') for s in line.split("\t")[1:]]
                key = vals[0].split(":")[0] if vals else "ch1"
                meta.setdefault(key, vals)
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = [p.strip('"') for p in line.split("\t")]
                if header is None:
                    header = parts
                else:
                    rows.append(parts)
    df = pd.DataFrame(rows, columns=header).set_index(header[0])
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df.index.name = "probe"
    return df, meta


def read_platform_annotation(gpl: str, cache_dir: str | None = None) -> pd.DataFrame:
    """Download (once) and parse a GEO platform annotation table.

    Returns a DataFrame with columns 'symbol' and 'entrez' indexed by probe.
    """
    cache_dir = cache_dir or CACHE
    num = gpl[3:]
    path = os.path.join(cache_dir, f"{gpl}.annot.gz")
    if not os.path.exists(path):
        import subprocess
        url = (f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL{num[:-3]}nnn/"
               f"{gpl}/annot/{gpl}.annot.gz")
        subprocess.run(["curl", "-s", "--max-time", "600", url, "-o", path], check=True)
    out = {}
    with gzip.open(path, "rt", errors="replace") as f:
        cols = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                cols = f.readline().rstrip("\n").split("\t")
                continue
            if line.startswith("!platform_table_end"):
                break
            if cols is None:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != len(cols):
                continue
            rec = dict(zip(cols, parts))
            out[parts[0]] = {
                "symbol": rec.get("Gene symbol", rec.get("Symbol", "")),
                "entrez": rec.get("Gene ID", rec.get("ENTREZ_GENE_ID", "")),
            }
    return pd.DataFrame.from_dict(out, orient="index")


def read_expression_csv_gz(path: str) -> pd.DataFrame:
    """Read a GEO processed CSV (genes x samples) with a leading index column."""
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    df = df[~df.index.duplicated(keep="first")]
    return df.apply(pd.to_numeric, errors="coerce")


def load_gmt(path: str) -> dict[str, list[str]]:
    sets = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 2:
                sets[parts[0]] = [g for g in parts[2:] if g]
    return sets


# --------------------------------------------------------------------------
# symbols
# --------------------------------------------------------------------------
def harmonise_symbols(genes) -> pd.Index:
    """Uppercase, strip whitespace and common suffix noise.

    Mouse symbols are mapped to their human-style uppercase form. This is a
    pragmatic orthology proxy; ambiguous symbols are flagged by the caller.
    """
    out = []
    for g in genes:
        s = str(g).strip().upper()
        s = re.sub(r"\s+", "", s)
        out.append(s)
    return pd.Index(out)


# --------------------------------------------------------------------------
# net
# --------------------------------------------------------------------------
@dataclass
class Network:
    genes: list[str]
    index: dict[str, int] = field(default_factory=dict)
    A: sp.csr_matrix | None = None

    def __post_init__(self):
        self.index = {g: i for i, g in enumerate(self.genes)}


def load_omnipath(path: str) -> Network:
    """Build a binary undirected interaction network from OmniPath TSV."""
    df = pd.read_csv(path, sep="\t", usecols=["source_genesymbol", "target_genesymbol"])
    df = df.dropna()
    edges = set()
    for u, v in zip(df.source_genesymbol, df.target_genesymbol):
        u, v = str(u).upper(), str(v).upper()
        if not u or not v or u == v:
            continue
        edges.add((u, v) if u < v else (v, u))
    genes = sorted({g for e in edges for g in e})
    idx = {g: i for i, g in enumerate(genes)}
    rows, cols = [], []
    for u, v in edges:
        rows += [idx[u], idx[v]]
        cols += [idx[v], idx[u]]
    data = np.ones(len(rows), dtype=np.float32)
    A = sp.csr_matrix((data, (rows, cols)), shape=(len(genes), len(genes)))
    return Network(genes=genes, A=A)


def align_expression(expr: pd.Series, net: Network) -> np.ndarray:
    """Map a gene-indexed expression vector onto the network node order (0 if absent)."""
    x = np.zeros(len(net.genes), dtype=np.float64)
    s = expr.copy()
    s.index = harmonise_symbols(s.index)
    s = s.groupby(level=0).mean()
    for g, v in s.items():
        i = net.index.get(g)
        if i is not None and np.isfinite(v) and v > 0:
            x[i] = v
    return x


def signalling_entropy(x: np.ndarray, A: sp.csr_matrix) -> float:
    """Expression-weighted signalling entropy rate S_R in bits per network step.

    p_ij = a_ij x_j / (A x)_i ; pi_i = x_i (A x)_i / x^T A x.
    """
    x = np.asarray(x, dtype=np.float64)
    x = np.where(np.isfinite(x) & (x > 0), x, 0.0)
    d = A @ x
    with np.errstate(divide="ignore", invalid="ignore"):
        xl = np.where(x > 0, x * np.log2(np.where(x > 0, x, 1.0)), 0.0)
    s = A @ xl
    ok = d > 0
    H = np.zeros_like(d)
    H[ok] = np.log2(d[ok]) - s[ok] / d[ok]
    H = np.clip(H, 0, None)
    pi = x * d
    tot = pi.sum()
    if tot <= 0:
        return float("nan")
    pi /= tot
    return float(np.sum(pi * H))


def entropy_null_distribution(x: np.ndarray, A: sp.csr_matrix, n_perm: int = 100,
                              seed: int = 0) -> np.ndarray:
    """Null S_R values with expression values permuted across network nodes."""
    rng = np.random.default_rng(seed)
    nz = np.flatnonzero(x > 0)
    vals = x[nz]
    out = np.empty(n_perm)
    for b in range(n_perm):
        xp = np.zeros_like(x)
        xp[nz] = rng.permutation(vals)
        out[b] = signalling_entropy(xp, A)
    return out


# --------------------------------------------------------------------------
# programs
# --------------------------------------------------------------------------
@dataclass
class ProgrammeSet:
    name: str
    markers: list[str]

    def present(self, gene_index: pd.Index) -> list[str]:
        gs = set(gene_index)
        return [m.upper() for m in self.markers if m.upper() in gs]


def zscore_genes(df: pd.DataFrame) -> pd.DataFrame:
    """Robust per-gene z-score across samples (median/MAD), clipped at +-10."""
    med = df.median(axis=1)
    mad = (df.sub(med, axis=0)).abs().median(axis=1)
    scale = 1.4826 * mad
    scale = scale.replace(0, np.nan)
    z = df.sub(med, axis=0).div(scale, axis=0)
    return z.clip(-10, 10).fillna(0)


def programme_scores(z: pd.DataFrame, programmes: list[ProgrammeSet],
                     min_markers: int = 3) -> pd.DataFrame:
    """Mean robust z-score of each programme's markers, per sample.

    Returns samples x programmes. Programmes with too few measured markers
    are returned as NaN columns (and flagged downstream).
    """
    idx = pd.Index(harmonise_symbols(z.index))
    zz = z.copy()
    zz.index = idx
    zz = zz.groupby(level=0).mean()
    out = {}
    for p in programmes:
        gs = [g for g in p.present(zz.index)]
        if len(gs) < min_markers:
            out[p.name] = pd.Series(np.nan, index=z.columns)
        else:
            out[p.name] = zz.loc[gs].mean(axis=0)
    return pd.DataFrame(out)


def lineage_distribution(scores: pd.DataFrame, temperature: float = 1.0,
                         relu: bool = True) -> pd.DataFrame:
    """Turn programme scores into a distribution over programmes.

    p_k proportional to exp(s_k / T), with optional ReLU clipping of negative
    scores to zero. Rows sum to one.
    """
    s = scores.to_numpy(dtype=float)
    if relu:
        s = np.clip(s, 0, None)
    s = s / temperature
    s = s - np.nanmax(s, axis=1, keepdims=True)
    e = np.exp(s)
    p = e / e.sum(axis=1, keepdims=True)
    return pd.DataFrame(p, index=scores.index, columns=scores.columns)


def shannon_entropy_bits(p) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    p = np.clip(p, 0, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        h = -np.nansum(np.where(p > 0, p * np.log2(np.where(p > 0, p, 1)), 0), axis=-1)
    return h


def lineage_information(scores: pd.DataFrame, temperature: float = 1.0) -> pd.DataFrame:
    """Lineage programme distribution and specificity I = log2 K - H(p)."""
    p = lineage_distribution(scores, temperature=temperature)
    K = p.shape[1]
    H = shannon_entropy_bits(p.to_numpy())
    return pd.DataFrame({"H_lineage": H, "I_lineage": np.log2(K) - H,
                         "effective_K": 2 ** H}, index=p.index)


# --------------------------------------------------------------------------
# turnover
# --------------------------------------------------------------------------
def fit_decay(times, values, min_t0=0.0, r2_min=0.5):
    """Fit y(t) = y0 * 2^(-t/h) on log2 scale.

    times in hours, values are linear (not log) intensities.
    Returns dict(half_life, k_per_h, y0, r2, n).
    """
    t = np.asarray(times, float)
    y = np.asarray(values, float)
    ok = np.isfinite(t) & np.isfinite(y) & (y > 0)
    if ok.sum() < 3:
        return None
    t, y = t[ok], y[ok]
    if y[0] <= min_t0:
        return None
    ly = np.log2(y)
    slope, intercept = np.polyfit(t, ly, 1)
    pred = slope * t + intercept
    ss_res = np.sum((ly - pred) ** 2)
    ss_tot = np.sum((ly - ly.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0
    if slope >= 0 or r2 < r2_min:
        return None
    h = -1.0 / slope
    return {"half_life": h, "k_per_h": math.log(2) / h, "y0": 2 ** intercept,
            "r2": r2, "n": int(ok.sum())}


# --------------------------------------------------------------------------
# thermo
# --------------------------------------------------------------------------
KB = 1.380649e-23
T_K = 310.15
KT_LN2 = KB * T_K * _LOG2  # joules per bit, ~2.97e-21 at 310 K
AVOGADRO = 6.02214076e23


def landauer_power(bits_per_s: float, temperature: float = T_K) -> float:
    """Minimum dissipative power (W) for an erasure flux in bits/s."""
    return bits_per_s * KB * temperature * _LOG2


def atp_energy_j(temperature: float = T_K, dg_atp_kj: float = 50.0) -> float:
    """Free energy of ATP hydrolysis in J (default 50 kJ/mol, ~20 kT)."""
    return dg_atp_kj * 1e3 / AVOGADRO


def record_model(alpha: float, beta: float, N: float = 1.0):
    """Two-state record 0 <-> 1 at stationarity.

    alpha, beta in per-time units; returns p1, reset flux R, stored bits,
    and bits erased per reset event under the ensemble convention.
    """
    p1 = alpha / (alpha + beta)
    p0 = 1 - p1
    R = N * alpha * beta / (alpha + beta)
    h = -p1 * math.log2(p1) - p0 * math.log2(p0) if 0 < p1 < 1 else 0.0
    return {"p1": p1, "R": R, "stored_bits": N * h,
            "bits_per_reset_ensemble": (h / p1) if p1 > 0 else float("nan"),
            "turnover_per_bit": R / (N * h) if h > 0 else float("inf")}


# --------------------------------------------------------------------------
# stats helpers
# --------------------------------------------------------------------------
def bootstrap_ci(x, stat=np.median, n=2000, seed=0, alpha=0.05):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    bs = np.array([stat(rng.choice(x, len(x), replace=True)) for _ in range(n)])
    return tuple(np.quantile(bs, [alpha / 2, 1 - alpha / 2]))


def cliffs_delta(a, b) -> float:
    """Cliff's delta effect size (probability of superiority minus inferiority)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    # Mann-Whitney U based, exact and O(n log n)-ish via sorting
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return 2 * u / (len(a) * len(b)) - 1


# --------------------------------------------------------------------------
# plot
# --------------------------------------------------------------------------
def set_style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": 300,
        "font.family": "DejaVu Sans", "font.size": 8,
        "axes.titlesize": 9, "axes.labelsize": 8,
        "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "legend.frameon": False, "lines.linewidth": 1.2,
        "savefig.bbox": "tight", "pdf.fonttype": 42,
    })
    return plt
