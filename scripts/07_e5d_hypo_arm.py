"""
Project 9 -- Exploratory test E5d (declared in ANALYSIS_PLAN.md, 2026-12-08): is the lupus
HYPO arm (106 mask-passing probes) aligned with the myeloid-lymphoid composition axis?

E5d-a  fraction of the 106 hypo probes with D < 0 (composition-aligned direction)
E5d-b  the same at locus level (probes merged when <= 2,000 bp apart on one chromosome)
E5d-c  Spearman(RA effect, D) over the 106 hypo probes
Baseline: 1,000 random sets from valid unmasked probes (seed 42). Exploratory, no alpha.
Reuses the loaders and statistics of 06_e5_composition.py so definitions are identical.
"""
import importlib.util
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("e5", HERE / "06_e5_composition.py")
e5 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e5)

GAP_BP, GAP_BP_DESCRIPTIVE = 2000, 10000


def cluster_labels(man: pd.DataFrame, gap: int) -> dict[str, int]:
    """Merge probes on one chromosome whose consecutive start gap is <= gap; return probe -> locus."""
    m = man.sort_values(["CpG_chrm", "CpG_beg"]).reset_index(drop=True)
    new = (m["CpG_chrm"] != m["CpG_chrm"].shift()) | (m["CpG_beg"].diff() > gap)
    return dict(zip(m["probeID"], new.cumsum().values))


def main() -> None:
    t0 = time.time()
    uni = (e5.DATA / "probe_universe_unmasked.txt").read_text().split()
    assert len(uni) == 421368, len(uni)
    uidx = {p: i for i, p in enumerate(uni)}
    sig, _ = e5.load_signature()
    hypo = sig[:106]
    hypo_i = np.array([uidx[p] for p in hypo])

    ph = pd.read_csv(e5.DATA / "gse42861_pheno.tsv", sep="\t", index_col=0)
    case = np.where(ph["disease state"] == "rheumatoid arthritis")[0]
    ctrl = np.where(ph["disease state"] == "Normal")[0]
    assert (len(case), len(ctrl)) == (354, 335)
    print("RA effect (GSE42861):", flush=True)
    eff_ra = e5.chunked_effect("gse42861", uni, case, ctrl)

    M = e5.cell_type_means(sorted(set(e5.MYELOID["plan"] + e5.MYELOID["alt"] + e5.LYMPHOID)), uni)
    lymph = np.mean([M[t] for t in e5.LYMPHOID], axis=0)
    D = {g: np.mean([M[t] for t in e5.MYELOID[g]], axis=0) - lymph for g in e5.MYELOID}
    valid = ~(np.isnan(D["plan"]) | np.isnan(D["alt"]) | np.isnan(eff_ra))
    assert valid[hypo_i].all(), "a hypo probe has NaN in D or RA effect"
    pool = np.where(valid)[0]

    man = pd.read_csv(e5.P8 / "HM450.hg38.manifest.gencode.v41.tsv.gz", sep="\t",
                      usecols=["CpG_chrm", "CpG_beg", "probeID"])
    man = man[man["probeID"].isin(set(hypo))]
    assert len(man) == 106 and man["probeID"].is_unique, len(man)
    lab = cluster_labels(man, GAP_BP)
    labs = np.array([lab[p] for p in hypo])
    n_loci = len(np.unique(labs))
    n_loci_10kb = len(set(cluster_labels(man, GAP_BP_DESCRIPTIVE).values()))
    print(f"Hypo probes: 106 | loci at {GAP_BP} bp gap: {n_loci} | at {GAP_BP_DESCRIPTIVE} bp gap: "
          f"{n_loci_10kb} (descriptive)", flush=True)

    rng = np.random.default_rng(e5.SEED)
    sets106 = np.array([rng.choice(pool, 106, replace=False) for _ in range(e5.N_SETS)])
    sets_loc = np.array([rng.choice(pool, n_loci, replace=False) for _ in range(e5.N_SETS)])

    results = {"n_hypo": 106, "n_loci_2kb": n_loci, "n_loci_10kb": n_loci_10kb,
               "n_sets": e5.N_SETS, "seed": e5.SEED}
    for g in ("plan", "alt"):
        d = D[g]
        print(f"\n=== {'PRIMARY GROUPING (plan wording)' if g == 'plan' else 'SENSITIVITY GROUPING'}: "
              f"myeloid = {' + '.join(e5.MYELOID[g])} ===", flush=True)
        a = e5.tails(float((d[hypo_i] < 0).mean()), (d[sets106] < 0).mean(axis=1))
        locus_d = np.array([d[hypo_i][labs == k].mean() for k in np.unique(labs)])
        b = e5.tails(float((locus_d < 0).mean()), (d[sets_loc] < 0).mean(axis=1))
        c = e5.tails(e5.spearman(eff_ra[hypo_i], d[hypo_i]),
                     np.array([e5.spearman(eff_ra[s], d[s]) for s in sets106]))
        for name, r, fmt in (("E5d-a probe-level fraction D<0", a, ".3f"),
                             (f"E5d-b locus-level fraction D<0 (n={n_loci})", b, ".3f"),
                             ("E5d-c Spearman(RA effect, D), 106 hypo probes", c, "+.3f")):
            print(f"{name}: {r['obs']:{fmt}} | random sets: mean {r['base_mean']:{fmt}}, "
                  f"2.5-97.5% [{r['base_p2_5']:{fmt}}, {r['base_p97_5']:{fmt}}] | "
                  f"empirical p_upper {r['p_upper']:.4f}, p_lower {r['p_lower']:.4f}", flush=True)
        results[g] = {"E5d_a": a, "E5d_b": b, "E5d_c": c}

    (e5.ROOT / "results" / "e5d_results.json").write_text(json.dumps(results, indent=2))
    print(f"\nSaved results/e5d_results.json (total {time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
