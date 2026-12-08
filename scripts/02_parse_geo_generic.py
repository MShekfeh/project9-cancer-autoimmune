"""
Project 9 -- Generic GEO series-matrix parser (streams; never loads text into pandas).

Usage:  python scripts/02_parse_geo_generic.py GSE148663

Reads data/<ACC>_series_matrix.txt.gz and writes, under data/:
    <acc>_beta_float32.npy   probes x samples, float32
    <acc>_probe_ids.txt      probe IDs (row order of the .npy)
    <acc>_pheno.tsv          one row per sample (column order of the .npy)

Rule #12 check: the table's sample-ID header must equal the metadata sample IDs.
String values 'na'/'NA'/'' in phenotype fields become real missing values.
"""
import gzip
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
NA_TOKENS = {"na", "", "null", "nan"}


def split_line(line: str) -> list[str]:
    """Split a tab-separated GEO line and strip quotes/whitespace from each field."""
    return [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]


def row_to_floats(vals: list[str]) -> np.ndarray:
    """Convert one probe row to float32; NA-like tokens become NaN."""
    try:
        return np.array(vals, dtype=np.float32)
    except ValueError:
        return np.array(
            [np.nan if v.strip('"').lower() in NA_TOKENS else float(v) for v in vals],
            dtype=np.float32,
        )


def main(acc: str) -> None:
    t0 = time.time()
    src = ROOT / "data" / f"{acc}_series_matrix.txt.gz"
    stem = ROOT / "data" / acc.lower()
    gsm_ids: list[str] = []
    chars: dict[str, list] = {}
    n_rows = 0

    with gzip.open(src, "rt") as fh:
        for line in fh:  # ---- metadata ----
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = split_line(line)[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = split_line(line)[1:]
                key = vals[0].split(":", 1)[0].strip()
                if key in chars:
                    raise RuntimeError(f"duplicate characteristic key '{key}'")
                chars[key] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
            elif line.startswith("!Sample_data_row_count"):
                n_rows = int(split_line(line)[1])
            elif line.startswith("!series_matrix_table_begin"):
                break
        else:
            raise RuntimeError("table marker not found")

        n_samples = len(gsm_ids)
        print(f"{acc}: {n_samples} samples, {n_rows} probe rows declared", flush=True)
        for k, v in chars.items():
            assert len(v) == n_samples, f"characteristic '{k}' has {len(v)} values"

        header = split_line(next(fh))  # ---- rule #12 ----
        assert header[0] == "ID_REF", header[0]
        assert header[1:] == gsm_ids, "table sample order != metadata sample order"
        print("Alignment check passed: table header == metadata GSM order", flush=True)

        data = np.empty((n_rows, n_samples), dtype=np.float32)  # ---- stream rows ----
        probe_ids: list[str] = []
        i = 0
        for line in fh:
            if line.startswith("!series_matrix_table_end"):
                break
            probe, rest = line.split("\t", 1)
            vals = rest.rstrip("\n").split("\t")
            assert len(vals) == n_samples, f"row {i} has {len(vals)} values"
            probe_ids.append(probe.strip('"'))
            data[i] = row_to_floats(vals)
            i += 1
            if i % 100000 == 0:
                print(f"  {i}/{n_rows} rows ({time.time() - t0:.0f}s)", flush=True)

    assert i == n_rows, f"read {i} rows, expected {n_rows}"
    assert len(set(probe_ids)) == n_rows, "duplicate probe IDs"
    n_nan = int(np.isnan(data).sum())
    print(f"Matrix {data.shape}, NaN cells: {n_nan} ({n_nan / data.size:.4%})")
    print(f"Value range: min {np.nanmin(data):.4f}, max {np.nanmax(data):.4f}")

    pheno = pd.DataFrame({"gsm": gsm_ids, **chars}).set_index("gsm")
    pheno = pheno.replace(
        {c: {v: np.nan for v in pheno[c].unique() if str(v).lower() in NA_TOKENS}
         for c in pheno.columns}
    )
    if "age" in pheno.columns:
        pheno["age"] = pd.to_numeric(pheno["age"], errors="coerce")
    pheno.to_csv(f"{stem}_pheno.tsv", sep="\t")
    Path(f"{stem}_probe_ids.txt").write_text("\n".join(probe_ids) + "\n")
    np.save(f"{stem}_beta_float32.npy", data)

    print("\nPhenotype columns:", list(pheno.columns))
    for c in pheno.columns:
        n_u = pheno[c].nunique(dropna=True)
        if n_u <= 10:
            print(f"\n{c}:\n{pheno[c].value_counts(dropna=False).to_string()}")
        else:
            print(f"\n{c}: {n_u} unique values for {len(pheno)} samples")
    print(f"\nDone in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python scripts/02_parse_geo_generic.py GSExxxxx")
    main(sys.argv[1])
