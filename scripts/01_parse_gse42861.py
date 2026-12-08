"""
Project 9, Stage 1 -- Stream-parse the GSE42861 series matrix (RA vs control, 450K).

Reads the 2.6 GB gzipped series matrix once, never loading it as text into
pandas. Outputs (all under data/):
    gse42861_beta_float32.npy   probes x samples, float32
    gse42861_probe_ids.txt      one probe ID per line (row order of the .npy)
    gse42861_pheno.tsv          one row per sample (column order of the .npy)

Rule #12 check: the table's sample-ID header must equal the metadata sample
IDs, in order, or the script stops.
"""
import gzip
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent  # project root, independent of cwd
SRC = ROOT / "data" / "GSE42861_series_matrix.txt.gz"
OUT_NPY = ROOT / "data" / "gse42861_beta_float32.npy"
OUT_PROBES = ROOT / "data" / "gse42861_probe_ids.txt"
OUT_PHENO = ROOT / "data" / "gse42861_pheno.tsv"
NA_TOKENS = {"NA", "", "null", "NaN", "nan"}


def split_line(line: str) -> list[str]:
    """Split a tab-separated GEO line and strip quotes/whitespace from each field."""
    return [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]


def row_to_floats(vals: list[str]) -> np.ndarray:
    """Convert one probe row to float32; unparseable tokens become NaN."""
    try:
        return np.array(vals, dtype=np.float32)
    except ValueError:
        return np.array(
            [np.nan if v.strip('"') in NA_TOKENS else float(v) for v in vals],
            dtype=np.float32,
        )


def main() -> None:
    t0 = time.time()
    gsm_ids: list[str] = []
    chars: dict[str, list[str]] = {}
    n_rows = 0

    with gzip.open(SRC, "rt") as fh:
        # ---- Part 1: metadata lines, up to the table marker ----
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = split_line(line)[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = split_line(line)[1:]
                key = vals[0].split(":", 1)[0].strip()
                chars[key] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
            elif line.startswith("!Sample_data_row_count"):
                n_rows = int(split_line(line)[1])
            elif line.startswith("!series_matrix_table_begin"):
                break
        else:
            raise RuntimeError("table marker not found")

        n_samples = len(gsm_ids)
        print(f"Metadata: {n_samples} samples, {n_rows} probe rows declared", flush=True)
        for k, v in chars.items():
            assert len(v) == n_samples, f"characteristic '{k}' has {len(v)} values"

        # ---- Part 2: rule #12 alignment check on the table header ----
        header = split_line(next(fh))
        assert header[0] == "ID_REF", header[0]
        assert header[1:] == gsm_ids, "table sample order != metadata sample order"
        print("Alignment check passed: table header == metadata GSM order", flush=True)

        # ---- Part 3: stream the probe rows into a preallocated float32 array ----
        data = np.empty((n_rows, n_samples), dtype=np.float32)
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
            if i % 50000 == 0:
                print(f"  {i}/{n_rows} rows ({time.time() - t0:.0f}s)", flush=True)

    assert i == n_rows, f"read {i} rows, expected {n_rows}"
    assert len(set(probe_ids)) == n_rows, "duplicate probe IDs"

    n_nan = int(np.isnan(data).sum())
    print(f"Matrix {data.shape}, NaN cells: {n_nan} ({n_nan / data.size:.4%})")
    print(f"Value range: min {np.nanmin(data):.4f}, max {np.nanmax(data):.4f}")

    pheno = pd.DataFrame({"gsm": gsm_ids, **chars}).set_index("gsm")
    pheno["age"] = pd.to_numeric(pheno["age"], errors="coerce")
    pheno.to_csv(OUT_PHENO, sep="\t")
    OUT_PROBES.write_text("\n".join(probe_ids) + "\n")
    np.save(OUT_NPY, data)

    print("\nPhenotype columns:", list(pheno.columns))
    print(pd.crosstab(pheno["disease state"], pheno["subject"]))
    print(f"Done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
