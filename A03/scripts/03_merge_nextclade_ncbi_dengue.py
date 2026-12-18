#!/usr/bin/env python3
"""
03_merge_nextclade_ncbi_dengue.py
============================

Tercera etapa del pipeline.

Combina:
  - NCBI_metadata_step1.tsv
  - nextclade/denv1/nextclade.tsv ... denv4
  - traducciones de Nextclade por CDS

  y produce:
  - NCBI_metadata_step3_nextclade.tsv
  - NCBI_nextclade_merge_report.txt

La cobertura por CDS reproduce la idea del script de Nextstrain
calculate-gene-coverage-from-nextclade-translation.py:

    cobertura = aminoácidos estándar / longitud de la traducción alineada

No elimina registros.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, Tuple

import pandas as pd
from Bio import SeqIO


STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
EXPECTED_CDS = ["C", "prM", "E", "NS1", "NS2A", "NS2B", "NS3", "NS4A", "2K", "NS4B", "NS5"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Integrar resultados de Nextclade con metadata curada de NCBI"
    )

    p.add_argument(
        "--metadata",
        required=True,
        help="Archivo TSV de metadata generado en 01_CURATION",
    )

    p.add_argument(
        "--nextclade-dir",
        required=True,
        help="Directorio results/ generado en 02_NEXTCLADE",
    )

    p.add_argument(
        "--outdir",
        required=True,
        help="Directorio de salida para 03_MERGE_NEXTCLADE",
    )

    return p.parse_args()


def clean(value) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip()


def load_nextclade_tables(base: Path) -> pd.DataFrame:
    """Concatena los cuatro TSV de Nextclade y añade el serotipo analizado."""
    tables = []
    for s in ["denv1", "denv2", "denv3", "denv4"]:
        path = base / s / "nextclade.tsv"
        if not path.exists():
            raise FileNotFoundError(f"Falta {path}. Ejecuta 02_run_nextclade_dengue.sh primero.")
        part = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if "seqName" not in part.columns:
            raise ValueError(f"{path} no contiene la columna 'seqName'.")
        part["nextclade_dataset_serotype"] = s
        tables.append(part)
    return pd.concat(tables, ignore_index=True)


def genotype_levels(value: str) -> Tuple[str, str, str]:
    """
    Separa la nomenclatura jerárquica observada en datasets DENV de Nextclade.

    Ejemplo documentado por Nextstrain:
        3III_B.3.2
          genotype      -> 3III
          major_lineage -> 3III_B
          minor_lineage -> 3III_B.3.2

    Si Nextclade solo asigna el genotipo, los niveles más detallados quedan vacíos.
    """
    value = clean(value)
    if not value:
        return "", "", ""

    if "_" not in value:
        return value, "", ""

    genotype, suffix = value.split("_", 1)
    first_lineage = suffix.split(".", 1)[0]
    major = f"{genotype}_{first_lineage}" if first_lineage else ""
    minor = value if "." in suffix else ""
    return genotype, major, minor


def calculate_translation_coverage(fasta_path: Path) -> Dict[str, float]:
    """
    Calcula cobertura de CDS exactamente con la lógica conceptual de Nextstrain:
    número de aminoácidos estándar / longitud total de traducción alineada.
    """
    result: Dict[str, float] = {}
    for record in SeqIO.parse(str(fasta_path), "fasta"):
        seq = str(record.seq).upper()
        if not seq:
            cov = 0.0
        else:
            valid = sum(aa in STANDARD_AA for aa in seq)
            cov = round(valid / len(seq), 3)
        result[record.id] = cov
    return result


def locate_translation_file(folder: Path, cds: str) -> Path | None:
    """Busca el archivo de traducción del CDS sin depender de mayúsculas/minúsculas."""
    direct = folder / f"{cds}.fasta"
    if direct.exists():
        return direct

    for path in folder.glob("*.fasta*"):
        if path.stem.lower() == cds.lower():
            return path
    return None


def choose_column(df: pd.DataFrame, candidates: list[str]) -> str | None:
    """Devuelve el primer nombre de columna que existe entre varios aliases."""
    for c in candidates:
        if c in df.columns:
            return c
    return None


def main() -> None:
    args = parse_args()
    metadata_path = Path(args.metadata).resolve()
    nextclade_dir = Path(args.nextclade_dir).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    metadata_dir = outdir / "metadata"
    report_dir = outdir / "reports"

    metadata_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 78)
    print("ETAPA 3 - INTEGRACIÓN NEXTCLADE + METADATA NCBI")
    print("=" * 78)
    print(f"Metadata entrada:    {metadata_path}")
    print(f"Nextclade entrada:   {nextclade_dir}")
    print(f"Directorio salida:   {outdir}")
    print()

    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False)
    nc = load_nextclade_tables(nextclade_dir)

    # ----------------------------------------------------------------------
    # 1) Crear columnas canónicas a partir de la salida real de Nextclade.
    # ----------------------------------------------------------------------
    nc["accession"] = nc["seqName"].map(clean)

    clade_col = choose_column(nc, ["clade", "Nextclade_pango", "nextcladePangoLineage"])
    coverage_col = choose_column(nc, ["coverage"])
    aln_start_col = choose_column(nc, ["alignmentStart"])
    aln_end_col = choose_column(nc, ["alignmentEnd"])
    failed_cds_col = choose_column(nc, ["failedCdses"])
    qc_status_col = choose_column(nc, ["qc.overallStatus", "qc.overall.status"])
    qc_score_col = choose_column(nc, ["qc.overallScore", "qc.overall.score"])

    nc["genotype_nextclade"] = nc[clade_col] if clade_col else ""
    nc["genome_coverage"] = nc[coverage_col] if coverage_col else ""
    nc["alignmentStart"] = nc[aln_start_col] if aln_start_col else ""
    nc["alignmentEnd"] = nc[aln_end_col] if aln_end_col else ""
    nc["failedCdses"] = nc[failed_cds_col] if failed_cds_col else ""
    nc["nextclade_qc_status"] = nc[qc_status_col] if qc_status_col else ""
    nc["nextclade_qc_score"] = nc[qc_score_col] if qc_score_col else ""

    levels = nc["genotype_nextclade"].map(genotype_levels)
    nc["genotype"] = [x[0] for x in levels]
    nc["major_lineage"] = [x[1] for x in levels]
    nc["minor_lineage"] = [x[2] for x in levels]

    # ----------------------------------------------------------------------
    # 2) Cobertura por CDS a partir de traducciones Nextclade.
    # ----------------------------------------------------------------------
    coverage_tables = []
    for s in ["denv1", "denv2", "denv3", "denv4"]:
        trans_dir = nextclade_dir / s / "translations"
        if not trans_dir.exists():
            raise FileNotFoundError(f"No existe {trans_dir}")

        serotype_accessions = set(nc.loc[nc["nextclade_dataset_serotype"] == s, "accession"])
        cov_df = pd.DataFrame({"accession": sorted(serotype_accessions)})

        for cds in EXPECTED_CDS:
            fasta = locate_translation_file(trans_dir, cds)
            column = f"{cds}_coverage"
            if fasta is None:
                # No abortamos por un CDS ausente: lo dejamos vacío y lo reportamos.
                cov_df[column] = ""
                continue
            values = calculate_translation_coverage(fasta)
            cov_df[column] = cov_df["accession"].map(values).fillna("")

        coverage_tables.append(cov_df)

    coverage = pd.concat(coverage_tables, ignore_index=True)

    # ----------------------------------------------------------------------
    # 3) Seleccionar columnas Nextclade canónicas y preservar el resto con
    #    prefijo nextclade__ para mantener trazabilidad sin colisiones.
    # ----------------------------------------------------------------------
    canonical = [
        "accession", "nextclade_dataset_serotype", "genotype_nextclade",
        "genotype", "major_lineage", "minor_lineage", "alignmentStart",
        "alignmentEnd", "genome_coverage", "failedCdses",
        "nextclade_qc_status", "nextclade_qc_score",
    ]

    extra_cols = [c for c in nc.columns if c not in canonical and c != "seqName"]
    extra = nc[["accession"] + extra_cols].copy()
    extra = extra.rename(columns={c: f"nextclade__{c}" for c in extra_cols})

    nc_core = nc[canonical].copy()
    nc_core = nc_core.merge(coverage, on="accession", how="left", validate="one_to_one")
    nc_core = nc_core.merge(extra, on="accession", how="left", validate="one_to_one")

    # Toda secuencia presente en nextclade.tsv fue analizada por Nextclade
    nc_core["nextclade_analyzed"] = "true"

    # ----------------------------------------------------------------------
    # 4) Merge 1:1 por accession con metadata de etapa 1.
    # ----------------------------------------------------------------------
    final = metadata.merge(nc_core, on="accession", how="left", validate="one_to_one")
    # Las secuencias de metadata que no aparecieron en nextclade.tsv

    # quedan como no analizadas.
    final["nextclade_analyzed"] = ( final["nextclade_analyzed"].fillna("false"))


    # Flags explícitos por resolución; NO equivalen todavía al filtro final del modelo.
    final["usable_country_level_after_nextclade"] = [
        "true" if hd == "true" and hc == "true" and na == "true" else "false"
        for hd, hc, na in zip(final["has_date"], final["has_country"], final["nextclade_analyzed"])
    ]
    final["usable_division_level_after_nextclade"] = [
        "true" if hd == "true" and hdv == "true" and na == "true" else "false"
        for hd, hdv, na in zip(final["has_date"], final["has_division"], final["nextclade_analyzed"])
    ]

    # ----------------------------------------------------------------------
    # 5) Guardar resultados y reporte.
    # ----------------------------------------------------------------------
    output = metadata_dir / "NCBI_metadata_step3_nextclade.tsv"
    final.to_csv(output, sep="\t", index=False)

    n_total = len(final)
    n_next = int((final["nextclade_analyzed"] == "true").sum())
    n_country = int((final["usable_country_level_after_nextclade"] == "true").sum())
    n_div = int((final["usable_division_level_after_nextclade"] == "true").sum())

    # ----------------------------------------------------------------------
    # Distribución de secuencias de México por serotipo.
    # Se contabilizan todos los registros de metadata de la etapa 1.
    # En esta etapa todavía no se eliminan secuencias.
    # ----------------------------------------------------------------------
    mexico = final[final["Country"] .fillna("").str.strip().str.lower().isin(["mexico", "méxico"])].copy()
    n_mexico = len(mexico)
    mexico_counts = {}

    for ser in ["DENV1", "DENV2", "DENV3", "DENV4"]:
        mexico_counts[ser] = int(mexico["serotype"].fillna("").str.upper().str.replace("-", "", regex=False).eq(ser).sum())

    report = [
        "=" * 78,
        "REPORTE DE INTEGRACIÓN NEXTCLADE - NCBI DENGUE",
        "=" * 78,
        f"Metadata de entrada: {metadata_path}",
        f"Directorio Nextclade: {nextclade_dir}",
        f"Metadata de salida: {output}",
        "",
        f"Registros metadata etapa 1: {n_total:,}",
        f"Registros con resultado Nextclade: {n_next:,}",
        f"Sin resultado Nextclade: {n_total - n_next:,}",
        f"Utilizables país+fecha+Nextclade: {n_country:,}",
        f"Utilizables división+fecha+Nextclade: {n_div:,}",
        "",
        "DISTRIBUCIÓN DE SECUENCIAS DE MÉXICO",
        "-" * 78,
        f"Total México: {n_mexico:,}",
        f"DENV1: {mexico_counts.get('DENV1', 0):,}",
        f"DENV2: {mexico_counts.get('DENV2', 0):,}",
        f"DENV3: {mexico_counts.get('DENV3', 0):,}",
        f"DENV4: {mexico_counts.get('DENV4', 0):,}",
        "",
        "Coberturas CDS esperadas:",
        "  " + ", ".join(EXPECTED_CDS),
        "",
        "NOTA: ningún registro fue eliminado automáticamente.",
    ]
    report_path = report_dir / "NCBI_merge_nextclade_step3_report.txt"

    report_path.write_text("\n".join(report) + "\n", encoding="utf-8")
        

    print("\nETAPA 3 COMPLETADA")
    print(f"Metadata integrada con Nextclade: {output}")
    print(f"Reporte: {report_path}")


if __name__ == "__main__":
    main()
