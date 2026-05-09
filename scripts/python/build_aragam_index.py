"""Build a DuckDB lookup index of Aragam 2022 CAD primary discovery sumstats.

Akış:
  1. Aragam zip içinden CAD_GWAS_primary_discovery_meta.tsv stream et.
  2. DuckDB tablosu: marker (PK), chr, pos_grch37, allele1, allele2, beta,
     se, p, n_case, n_total, meta_subset.
  3. Index'ler: marker, (chr, pos_grch37).

Sonuç: data/metadata/aragam2022_lookup.duckdb (~ 1-1.5 GB beklenir).

Bir kerelik çalıştırılır; Faz 2 her protein için saniyeler içinde lookup yapar.
"""
from __future__ import annotations

import os
import sys
import time
import zipfile
from pathlib import Path

import duckdb

ROOT = Path("/Users/apple/Desktop/gwas")
ARAGAM_ZIP = ROOT / "data/raw/Aragam_2022_CARDIoGRAM_CAD_GWAS.zip"
ARAGAM_INNER = "CAD_GWAS_primary_discovery_meta.tsv"
DB_PATH = ROOT / "data/metadata/aragam2022_lookup.duckdb"


def main() -> int:
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    if DB_PATH.exists():
        print(f"Mevcut DB siliniyor: {DB_PATH}")
        DB_PATH.unlink()

    # Önce tsv'yi zip'ten çıkar (DuckDB read_csv direkt zip okumuyor)
    extracted = ROOT / "data/raw/aragam_primary_discovery.tsv"
    if not extracted.exists():
        print(f"TSV ZIP'ten çıkarılıyor → {extracted} (~3.1 GB)...", flush=True)
        t0 = time.time()
        with zipfile.ZipFile(ARAGAM_ZIP) as z, z.open(ARAGAM_INNER) as src, open(extracted, "wb") as dst:
            while True:
                chunk = src.read(1 << 20)
                if not chunk:
                    break
                dst.write(chunk)
        print(f"  bitti {time.time() - t0:.0f}s, {extracted.stat().st_size/1e9:.2f} GB")

    print(f"DuckDB DB oluşturuluyor: {DB_PATH}", flush=True)
    con = duckdb.connect(str(DB_PATH))

    print("read_csv + CREATE TABLE...", flush=True)
    t0 = time.time()
    # Aragam README'ye göre kolon tipleri:
    #   MarkerName VARCHAR, CHR INT, BP INT, Allele1 VARCHAR (lowercase),
    #   Allele2 VARCHAR, Freq1 DOUBLE, Effect DOUBLE, StdErr DOUBLE,
    #   P-value DOUBLE, Cases INT, N INT, Meta_analysis VARCHAR
    con.execute(
        f"""
        CREATE TABLE aragam AS
        SELECT
            MarkerName               AS marker,
            CAST(CHR AS INTEGER)     AS chr,
            CAST(BP AS INTEGER)      AS pos_grch37,
            UPPER(Allele1)           AS effect_allele,
            UPPER(Allele2)           AS other_allele,
            CAST(Freq1 AS DOUBLE)    AS eaf,
            CAST(Effect AS DOUBLE)   AS beta,
            CAST(StdErr AS DOUBLE)   AS se,
            CAST("P-value" AS DOUBLE) AS p,
            CAST(Cases AS INTEGER)   AS n_case,
            CAST(N AS INTEGER)       AS n_total,
            Meta_analysis            AS meta_subset
        FROM read_csv_auto('{extracted}', delim='\t', header=true,
                           types={{'CHR':'INTEGER','BP':'INTEGER','Cases':'INTEGER','N':'INTEGER'}});
        """
    )
    n = con.sql("SELECT COUNT(*) FROM aragam").fetchone()[0]
    print(f"  table loaded: {n:,} rows  ({time.time() - t0:.0f}s)")

    print("Index'ler oluşturuluyor...", flush=True)
    t0 = time.time()
    con.execute("CREATE UNIQUE INDEX idx_marker ON aragam(marker)")
    con.execute("CREATE INDEX idx_chrpos ON aragam(chr, pos_grch37)")
    print(f"  indexler bitti  ({time.time() - t0:.0f}s)")

    # Sample size summary
    print("\n=== Tablo özet ===")
    print(con.sql("SELECT COUNT(*) AS rows, MIN(pos_grch37) AS min_pos, MAX(pos_grch37) AS max_pos FROM aragam").fetchall())
    print(con.sql("SELECT meta_subset, COUNT(*) AS n FROM aragam GROUP BY meta_subset ORDER BY n DESC").fetchall())
    print(con.sql("SELECT chr, COUNT(*) AS n FROM aragam GROUP BY chr ORDER BY chr").fetchall())

    # Quick PCSK9 lead test
    pcsk9 = con.sql("SELECT * FROM aragam WHERE marker = '1:55505647_G_T'").fetchone()
    print(f"\nSanity (PCSK9 lead 1:55505647_G_T): {pcsk9}")

    con.close()
    print(f"\nDB hazır: {DB_PATH}  ({DB_PATH.stat().st_size/1e9:.2f} GB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
