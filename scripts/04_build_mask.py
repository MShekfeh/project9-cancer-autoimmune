"""
Project 9 -- Build the probe mask from the Zhou lab HM450 hg38 manifest.

Reads only probeID + MASK_general. Reports how many shared probes and how many
Project 8 stable probes are masked. Writes:
    data/masked_probes_general.txt   probes with MASK_general == TRUE
    data/probe_universe_unmasked.txt shared probes that pass the mask
Probes absent from the manifest are reported and kept OUT of the universe
(we cannot vouch for a probe the annotation does not describe).
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "data" / "HM450.hg38.manifest.tsv.gz"
SHARED = ROOT / "data" / "gse148663_probe_ids.txt"
STABLE = Path.home() / "projects" / "project8-SLE-methylation" / "data" / "stable_probes_direction.tsv"


def main() -> None:
    man = pd.read_csv(MANIFEST, sep="\t", usecols=["probeID", "MASK_general"])
    print("Manifest rows:", len(man), "| unique probeIDs:", man["probeID"].nunique())
    print("Raw MASK_general values:\n", man["MASK_general"].value_counts(dropna=False).to_string())

    masked_flag = man["MASK_general"].astype(str).str.upper().isin(["TRUE", "1", "T"])
    masked = set(man.loc[masked_flag, "probeID"])
    in_manifest = set(man["probeID"])

    shared = SHARED.read_text().split()
    absent = [p for p in shared if p not in in_manifest]
    m_shared = [p for p in shared if p in masked]
    universe = [p for p in shared if p in in_manifest and p not in masked]
    print(f"\nShared probes: {len(shared)}")
    print(f"  absent from manifest: {len(absent)}")
    print(f"  masked (MASK_general): {len(m_shared)} ({len(m_shared) / len(shared):.1%})")
    print(f"  unmasked probe universe: {len(universe)}")

    st = pd.read_csv(STABLE, sep="\t")
    st["masked"] = st["probeID"].isin(masked)
    st["absent"] = ~st["probeID"].isin(in_manifest)
    print("\nProject 8 stable probes by direction:")
    print(st.groupby("direction")[["masked", "absent"]].agg(["sum", "count"]).to_string())
    n_hypo_ok = int(((st["direction"] == "hypo_in_SLE") & ~st["masked"] & ~st["absent"]).sum())
    print(f"Hypo probes passing the mask (primary signature size): {n_hypo_ok}")

    (ROOT / "data" / "masked_probes_general.txt").write_text("\n".join(sorted(masked)) + "\n")
    (ROOT / "data" / "probe_universe_unmasked.txt").write_text("\n".join(universe) + "\n")


if __name__ == "__main__":
    main()
