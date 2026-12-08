"""
Project 9 -- Convert the Project 8 GSE82218 parquet (samples x probes) into the
same probes x samples float32 layout used for GSE42861 / GSE148663.

Inputs  (Project 8 folder): gse82218_beta_matrix_full.parquet, sample_metadata.tsv,
                            stable_probes_direction.tsv
Inputs  (this project):     data/gse148663_probe_ids.txt  (defines shared probe order)
Outputs (data/):            gse82218_beta_float32.npy, gse82218_probe_ids.txt,
                            gse82218_pheno.tsv

Checks: sample IDs align between parquet and metadata (by ID, order reported);
the 65 'rs' control probes are dropped; the probe set equals GSE148663's;
all 460 stable probes are present with 116 hypo / 344 hyper.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
P8 = Path.home() / "projects" / "project8-SLE-methylation" / "data"
PARQUET = P8 / "gse82218_beta_matrix_full.parquet"
META = P8 / "sample_metadata.tsv"
STABLE = P8 / "stable_probes_direction.tsv"
PROBES_REF = ROOT / "data" / "gse148663_probe_ids.txt"
STEM = ROOT / "data" / "gse82218"


def main() -> None:
    f = pq.ParquetFile(PARQUET, thrift_string_size_limit=10**9,
                       thrift_container_size_limit=10**9)
    table = f.read()
    names = table.schema.names
    assert names[-1] == "gsm_id", names[-1]
    gsm_parquet = table.column("gsm_id").to_pylist()
    n_samples = len(gsm_parquet)
    print(f"Parquet: {n_samples} samples, {len(names) - 1} probe columns")

    # ---- Rule #12: align parquet rows to metadata by ID ----
    meta = pd.read_csv(META, sep="\t")
    assert meta["gsm_id"].is_unique, "duplicate gsm_id in metadata"
    assert set(meta["gsm_id"]) == set(gsm_parquet), "sample ID sets differ"
    print("Parquet row order == metadata order:", list(meta["gsm_id"]) == gsm_parquet)
    pos = {g: i for i, g in enumerate(gsm_parquet)}
    sample_idx = np.array([pos[g] for g in meta["gsm_id"]])  # metadata order

    # ---- Shared probe order from GSE148663; drop rs controls ----
    ref = PROBES_REF.read_text().split()
    have = set(names[:-1])
    ref_set = set(ref)
    name_to_i = {n: i for i, n in enumerate(names)}
    missing = [p for p in ref if p not in have]
    extra = [p for p in names[:-1] if p not in ref_set]
    print(f"Reference probes missing from parquet: {len(missing)}; "
          f"parquet probes not in reference: {len(extra)} "
          f"(rs-prefixed: {sum(p.startswith('rs') for p in extra)})")
    assert not missing, f"{len(missing)} reference probes missing, e.g. {missing[:5]}"
    assert all(p.startswith("rs") for p in extra), "non-rs probes would be dropped"

    # ---- Fill a probes x samples float32 array, one probe at a time ----
    data = np.empty((len(ref), n_samples), dtype=np.float32)
    for k, p in enumerate(ref):
        col = table.column(name_to_i[p]).to_numpy()
        data[k] = col[sample_idx]
    n_nan = int(np.isnan(data).sum())
    print(f"Matrix {data.shape}, NaN cells: {n_nan} ({n_nan / data.size:.4%}), "
          f"probes with any NaN: {int(np.isnan(data).any(axis=1).sum())}")
    print(f"Value range: min {np.nanmin(data):.4f}, max {np.nanmax(data):.4f}")

    # ---- Stable-probe sanity check against Project 8's numbers ----
    st = pd.read_csv(STABLE, sep="\t")
    idx = {p: i for i, p in enumerate(ref)}
    absent = [p for p in st["probeID"] if p not in idx]
    print(f"Stable probes: {len(st)}, absent from shared set: {len(absent)}")
    print(st["direction"].value_counts().to_string())
    assert not absent, absent[:5]

    # ---- Save ----
    np.save(f"{STEM}_beta_float32.npy", data)
    Path(f"{STEM}_probe_ids.txt").write_text("\n".join(ref) + "\n")
    meta = meta.rename(columns={"age_years": "age"}).set_index("gsm_id")
    meta.to_csv(f"{STEM}_pheno.tsv", sep="\t")
    print("\nGroups:\n" + meta["group"].value_counts().to_string())
    print("Sex:\n" + meta["sex"].value_counts().to_string())
    print("Age: mean %.1f, min %d, max %d" % (meta["age"].mean(), meta["age"].min(), meta["age"].max()))


if __name__ == "__main__":
    main()
