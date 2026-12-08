"""
Project 9 -- Primary tests P1 (RA, GSE42861) and P2 (breast cancer, GSE148663),
plus secondary S1, S2, S3, S6, exactly as declared in ANALYSIS_PLAN.md.

Effect per probe = mean beta(cases) - mean beta(controls).
P: count of the 106 mask-passing lupus-hypo probes with effect < 0, versus a null from
permuting case/control labels (10,000 draws, seed 42). Only signature rows are needed,
so the permutation is one matrix product, not a pass over 485k probes.
p = (1 + #(null >= observed)) / (B + 1). Alpha = 0.025 for P1 and P2.
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
P8 = Path.home() / "projects" / "project8-SLE-methylation" / "data"
B, SEED = 10_000, 42

COHORTS = {
    "P1_RA_GSE42861": dict(acc="gse42861", case="rheumatoid arthritis", ctrl="Normal", n=(354, 335)),
    "P2_BC_GSE148663": dict(acc="gse148663", case="sporadic breast cancer", ctrl="healthy control", n=(22, 10)),
}


def load_signature():
    """Return (hypo106, hyper296, hypo_masked10) DataFrames from Project 8's stable set."""
    st = pd.read_csv(P8 / "stable_probes_direction.tsv", sep="\t")
    masked = set((DATA / "masked_probes_general.txt").read_text().split())
    st["masked"] = st["probeID"].isin(masked)
    assert (st.loc[st.direction == "hypo_in_SLE", "delta_beta"] < 0).all(), "sign convention"
    assert (st.loc[st.direction == "hyper_in_SLE", "delta_beta"] > 0).all(), "sign convention"
    hypo = st[(st.direction == "hypo_in_SLE") & ~st.masked]
    hyper = st[(st.direction == "hyper_in_SLE") & ~st.masked]
    hypo_m = st[(st.direction == "hypo_in_SLE") & st.masked]
    assert (len(hypo), len(hyper), len(hypo_m)) == (106, 296, 10), (len(hypo), len(hyper), len(hypo_m))
    return hypo, hyper, hypo_m


def load_cohort(acc, probes):
    """Rows for `probes` (in the given order) as float64, plus the phenotype table."""
    ids = (DATA / f"{acc}_probe_ids.txt").read_text().split()
    pos = {p: i for i, p in enumerate(ids)}
    rows = np.array([pos[p] for p in probes])
    order = np.argsort(rows)
    X = np.load(DATA / f"{acc}_beta_float32.npy", mmap_mode="r")
    sub = np.empty((len(rows), X.shape[1]))
    sub[order] = np.asarray(X[rows[order], :], dtype=np.float64)
    pheno = pd.read_csv(DATA / f"{acc}_pheno.tsv", sep="\t", index_col=0)
    assert pheno.shape[0] == X.shape[1], "pheno rows != array columns"
    assert not np.isnan(sub).any(), "NaN in signature rows"
    return sub, pheno


def perm_effects(sub, n_case, seed):
    """Case-minus-control mean difference for B label permutations (probes x B)."""
    n = sub.shape[1]
    rng = np.random.default_rng(seed)
    idx = np.argsort(rng.random((B, n)), axis=1)[:, :n_case]
    L = np.zeros((B, n))
    np.put_along_axis(L, idx, 1.0, axis=1)
    case_sum = sub @ L.T
    return case_sum / n_case - (sub.sum(axis=1)[:, None] - case_sum) / (n - n_case)


def p_upper(obs, null):
    return (1 + int((null >= obs).sum())) / (len(null) + 1)


def p_lower(obs, null):
    return (1 + int((null <= obs).sum())) / (len(null) + 1)


def main() -> None:
    t0 = time.time()
    hypo, hyper, hypo_m = load_signature()
    probes = list(hypo.probeID) + list(hyper.probeID) + list(hypo_m.probeID)
    i_hypo, i_hyper, i_hm = slice(0, 106), slice(106, 402), slice(402, 412)
    lupus_d = np.concatenate([hypo.delta_beta.values, hyper.delta_beta.values])
    lupus_rank = rankdata(lupus_d)
    results = {"B": B, "seed": SEED, "n_hypo": 106, "n_hyper": 296}

    for name, c in COHORTS.items():
        sub, ph = load_cohort(c["acc"], probes)
        is_case = (ph["disease state"] == c["case"]).values
        is_ctrl = (ph["disease state"] == c["ctrl"]).values
        assert (is_case.sum(), is_ctrl.sum()) == c["n"], (is_case.sum(), is_ctrl.sum())
        assert is_case.sum() + is_ctrl.sum() == len(ph), "unexpected labels"
        obs = sub[:, is_case].mean(1) - sub[:, is_ctrl].mean(1)
        perm = perm_effects(sub, int(is_case.sum()), SEED)
        print(f"\n=== {name}: {int(is_case.sum())} cases / {int(is_ctrl.sum())} controls "
              f"({time.time() - t0:.0f}s) ===", flush=True)

        out = {}
        # ---- PRIMARY: fraction of 106 hypo probes with effect < 0 ----
        k = int((obs[i_hypo] < 0).sum())
        null = (perm[i_hypo] < 0).sum(axis=0)
        out["PRIMARY"] = dict(k=k, n=106, frac=k / 106, null_mean=float(null.mean() / 106),
                              null_p95=float(np.percentile(null, 95) / 106),
                              p_upper=p_upper(k, null), p_lower=p_lower(k, null),
                              median_effect=float(np.median(obs[i_hypo])))
        print(f"PRIMARY  hypo probes lower in cases: {k}/106 = {k / 106:.3f} | null mean "
              f"{null.mean() / 106:.3f}, 95th pct {np.percentile(null, 95) / 106:.3f} | "
              f"p(concordant) = {out['PRIMARY']['p_upper']:.4f} (alpha 0.025) | "
              f"median effect {out['PRIMARY']['median_effect']:+.4f}")

        # ---- S1: hyper probes with effect > 0 ----
        k = int((obs[i_hyper] > 0).sum())
        null = (perm[i_hyper] > 0).sum(axis=0)
        out["S1"] = dict(k=k, n=296, frac=k / 296, null_mean=float(null.mean() / 296),
                         p_upper=p_upper(k, null))
        print(f"S1 (sec) hyper probes higher in cases: {k}/296 = {k / 296:.3f} | null mean "
              f"{null.mean() / 296:.3f} | p = {out['S1']['p_upper']:.4f}")

        # ---- S2: Spearman of effects vs lupus delta beta over 402 probes ----
        r_obs = float(np.corrcoef(rankdata(obs[:402]), lupus_rank)[0, 1])
        pr = rankdata(perm[:402], axis=0)
        pr = pr - pr.mean(0)
        lr = lupus_rank - lupus_rank.mean()
        r_null = (pr * lr[:, None]).sum(0) / np.sqrt((pr ** 2).sum(0) * (lr ** 2).sum())
        out["S2"] = dict(rho=r_obs, null_p95=float(np.percentile(r_null, 95)),
                         p_upper=p_upper(r_obs, r_null))
        print(f"S2 (sec) Spearman rho (402 probes) = {r_obs:+.3f} | null 95th pct "
              f"{np.percentile(r_null, 95):+.3f} | p = {out['S2']['p_upper']:.4f}")

        # ---- S3: discordance = lower tail of the primary null (exploratory) ----
        out["S3"] = dict(p_lower=out["PRIMARY"]["p_lower"])
        print(f"S3 (expl) discordance, lower-tail p of primary = {out['S3']['p_lower']:.4f}")

        # ---- S6: all 116 hypo probes (incl. 10 masked) ----
        idx116 = np.r_[0:106, 402:412]
        k = int((obs[idx116] < 0).sum())
        null = (perm[idx116] < 0).sum(axis=0)
        out["S6"] = dict(k=k, n=116, frac=k / 116, p_upper=p_upper(k, null))
        print(f"S6 (sens) all 116 hypo probes lower in cases: {k}/116 = {k / 116:.3f} | "
              f"p = {out['S6']['p_upper']:.4f}")
        results[name] = out

    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "primary_tests_results.json").write_text(json.dumps(results, indent=2))
    print(f"\nSaved results/primary_tests_results.json  (total {time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
