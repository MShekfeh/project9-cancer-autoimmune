"""
Project 9 -- Exploratory test E5 (declared in ANALYSIS_PLAN.md, 2026-12-08): does blood
cell composition (myeloid vs lymphoid) track the RA and lupus signature effects?

D = mean over myeloid cell types of per-type mean beta
    minus mean over lymphoid cell types of per-type mean beta
(GSE35069 sorted leukocytes, 6 donors per type; whole blood and PBMC excluded).

E5a  fraction of the lupus-hyper signature probes with D > 0, vs all unmasked probes
E5b  Spearman(RA effect, D) over the signature probes
E5c  Spearman(lupus delta beta, D) over the same probes
Baseline: 1,000 random probe sets from the unmasked universe (seed 42).
Exploratory: no alpha. Grouping 'plan' = plan wording; 'alt' = sensitivity.
"""
import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
P8 = Path.home() / "projects" / "project8-SLE-methylation" / "data"
N_SETS, SEED = 1000, 42
MYELOID = {"plan": ["Granulocytes", "CD14+ Monocytes"],
           "alt": ["Neutrophils", "Eosinophils", "CD14+ Monocytes"]}
LYMPHOID = ["CD4+ T cells", "CD8+ T cells", "CD56+ NK cells", "CD19+ B cells"]


def read_ids(acc: str) -> list[str]:
    """Probe IDs (row order) of a parsed cohort array."""
    return (DATA / f"{acc}_probe_ids.txt").read_text().split()


def load_signature() -> tuple[list[str], np.ndarray]:
    """106 mask-passing hypo probes then 296 hyper probes, with Project 8 delta beta."""
    st = pd.read_csv(P8 / "stable_probes_direction.tsv", sep="\t")
    masked = set((DATA / "masked_probes_general.txt").read_text().split())
    st = st[~st["probeID"].isin(masked)]
    hypo, hyper = st[st.direction == "hypo_in_SLE"], st[st.direction == "hyper_in_SLE"]
    assert (len(hypo), len(hyper)) == (106, 296), (len(hypo), len(hyper))
    return (list(hypo.probeID) + list(hyper.probeID),
            np.concatenate([hypo.delta_beta.values, hyper.delta_beta.values]))


def chunked_effect(acc: str, uni: list[str], case_idx, ctrl_idx) -> np.ndarray:
    """Case-minus-control mean beta for every universe probe, read in 40k-row chunks."""
    pos = {p: i for i, p in enumerate(read_ids(acc))}
    rows = np.array([pos[p] for p in uni])
    assert np.all(np.diff(rows) > 0), "universe rows not ascending"
    X = np.load(DATA / f"{acc}_beta_float32.npy", mmap_mode="r")
    out, t0 = np.empty(len(rows)), time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for s in range(0, len(rows), 40000):
            r = rows[s:s + 40000]
            blk = np.asarray(X[r, :])
            out[s:s + len(r)] = (np.nanmean(blk[:, case_idx], axis=1, dtype=np.float64)
                                 - np.nanmean(blk[:, ctrl_idx], axis=1, dtype=np.float64))
            print(f"  {acc}: {s + len(r)}/{len(rows)} probes ({time.time() - t0:.0f}s)", flush=True)
    return out


def cell_type_means(types: list[str], uni: list[str]) -> dict[str, np.ndarray]:
    """Per-cell-type mean beta (nanmean over the 6 donors) for every universe probe."""
    pos = {p: i for i, p in enumerate(read_ids("gse35069"))}
    rows = np.array([pos[p] for p in uni])
    X = np.load(DATA / "gse35069_beta_float32.npy")
    ph = pd.read_csv(DATA / "gse35069_pheno.tsv", sep="\t", index_col=0)
    assert X.shape[1] == len(ph)
    labels, sub, out = ph["tissue/cell type"].values, X[rows], {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for t in types:
            cols = np.where(labels == t)[0]
            assert len(cols) == 6, (t, len(cols))
            out[t] = np.nanmean(sub[:, cols], axis=1)
    return out


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    """Spearman rank correlation (inputs must not contain NaN)."""
    return float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])


def tails(obs: float, base: np.ndarray) -> dict:
    """Summary of a random-set baseline and the observed value's position in it."""
    return dict(obs=obs, base_mean=float(base.mean()),
                base_p2_5=float(np.percentile(base, 2.5)), base_p97_5=float(np.percentile(base, 97.5)),
                p_upper=(1 + int((base >= obs).sum())) / (len(base) + 1),
                p_lower=(1 + int((base <= obs).sum())) / (len(base) + 1))


def main() -> None:
    t0 = time.time()
    uni = (DATA / "probe_universe_unmasked.txt").read_text().split()
    assert len(uni) == 421368, len(uni)
    uidx = {p: i for i, p in enumerate(uni)}
    sig, lupus_delta = load_signature()
    sig_i = np.array([uidx[p] for p in sig])  # KeyError if a signature probe is not in the universe

    print("RA effect (GSE42861):", flush=True)
    ph = pd.read_csv(DATA / "gse42861_pheno.tsv", sep="\t", index_col=0)
    case, ctrl = (np.where(ph["disease state"] == "rheumatoid arthritis")[0],
                  np.where(ph["disease state"] == "Normal")[0])
    assert (len(case), len(ctrl)) == (354, 335)
    eff_ra = chunked_effect("gse42861", uni, case, ctrl)

    print("Lupus effect (GSE82218), recomputed for baseline sets:", flush=True)
    ph8 = pd.read_csv(DATA / "gse82218_pheno.tsv", sep="\t", index_col=0)
    case8, ctrl8 = (np.where(ph8["group"].isin(["SLE", "SLE+LN"]))[0], np.where(ph8["group"] == "NC")[0])
    assert (len(case8), len(ctrl8)) == (30, 25)
    eff_lupus = chunked_effect("gse82218", uni, case8, ctrl8)
    diff = np.abs(eff_lupus[sig_i] - lupus_delta)
    print(f"Check: Project 8 delta beta vs recomputed, signature probes: "
          f"max |diff| = {np.nanmax(diff):.2e}, mean = {np.nanmean(diff):.2e}", flush=True)

    M = cell_type_means(sorted(set(MYELOID["plan"] + MYELOID["alt"] + LYMPHOID)), uni)
    lymph = np.mean([M[t] for t in LYMPHOID], axis=0)
    D = {g: np.mean([M[t] for t in MYELOID[g]], axis=0) - lymph for g in MYELOID}

    valid = ~(np.isnan(D["plan"]) | np.isnan(D["alt"]) | np.isnan(eff_ra) | np.isnan(eff_lupus))
    sv = valid[sig_i]
    print(f"Valid universe probes: {int(valid.sum())}/{len(uni)}; signature probes used: "
          f"{int(sv.sum())}/402 (dropped {int((~sv).sum())})", flush=True)
    sig_use, delta_use = sig_i[sv], lupus_delta[sv]
    hyper_use = sig_i[106:][sv[106:]]
    pool = np.where(valid)[0]
    rng = np.random.default_rng(SEED)
    sets_sig = np.array([rng.choice(pool, len(sig_use), replace=False) for _ in range(N_SETS)])
    sets_hyp = np.array([rng.choice(pool, len(hyper_use), replace=False) for _ in range(N_SETS)])

    results = {"n_sig_used": int(sv.sum()), "n_hyper_used": len(hyper_use), "n_sets": N_SETS, "seed": SEED}
    for g in ("plan", "alt"):
        d = D[g]
        label = "PRIMARY GROUPING (plan wording)" if g == "plan" else "SENSITIVITY GROUPING"
        print(f"\n=== {label}: myeloid = {' + '.join(MYELOID[g])} ===", flush=True)
        a_obs = float((d[hyper_use] > 0).mean())
        a = tails(a_obs, (d[sets_hyp] > 0).mean(axis=1))
        a["frac_all_unmasked"] = float((d[pool] > 0).mean())
        b = tails(spearman(eff_ra[sig_use], d[sig_use]),
                  np.array([spearman(eff_ra[s], d[s]) for s in sets_sig]))
        c = tails(spearman(delta_use, d[sig_use]),
                  np.array([spearman(eff_lupus[s], d[s]) for s in sets_sig]))
        print(f"E5a hyper probes with D>0: {a_obs:.3f} (n={len(hyper_use)}) | all unmasked probes: "
              f"{a['frac_all_unmasked']:.3f} | random sets: mean {a['base_mean']:.3f}, "
              f"2.5-97.5% [{a['base_p2_5']:.3f}, {a['base_p97_5']:.3f}]")
        for name, r in (("E5b Spearman(RA effect, D)", b), ("E5c Spearman(lupus delta, D)", c)):
            print(f"{name}: {r['obs']:+.3f} | random sets: mean {r['base_mean']:+.3f}, "
                  f"2.5-97.5% [{r['base_p2_5']:+.3f}, {r['base_p97_5']:+.3f}] | "
                  f"empirical p_upper {r['p_upper']:.4f}, p_lower {r['p_lower']:.4f}")
        results[g] = {"E5a": a, "E5b": b, "E5c": c}

    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "e5_results.json").write_text(json.dumps(results, indent=2))
    print(f"\nSaved results/e5_results.json (total {time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
