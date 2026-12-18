#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
03_merge_nextclade_dengue_gisaid.py

Integra:
  - metadata GISAID curado de etapa 1
  - salida Nextclade por DENV1-4
  - traducciones por CDS

y genera un metadata GISAID final enriquecido.

python Code/Curacion/03_merge_nextclade_gisaid_dengue.py \
  --metadata Data/Genomica/GISAID/01_CURATION/metadata/GISAID_metadata_step1.tsv \
  --nextclade-dir Data/Genomica/GISAID/02_NEXTCLADE/results \
  --outdir Data/Genomica/GISAID/03_MERGE_NEXTCLADE

NO elimina registros.
"""

import argparse
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO


GENES = ["C", "prM", "E", "NS1", "NS2A", "NS2B", "NS3", "NS4A", "2K", "NS4B", "NS5"]
AA_STANDARD = set("ACDEFGHIKLMNPQRSTVWY")


def parse_args():
    p = argparse.ArgumentParser(
        description="Integrar resultados de Nextclade con metadata curada de GISAID"
    )

    p.add_argument(
        "--metadata",
        required=True,
        help="Archivo TSV o CSV de metadata generado en 01_CURATION",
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


def read_metadata(path):
    path = Path(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path, dtype="string", keep_default_na=False)
    return pd.read_csv(path, sep="\t", dtype="string", keep_default_na=False)


def gene_coverage_from_translation(fasta_path):
    """
    Misma lógica esencial que Nextstrain:
      cobertura CDS = aminoácidos estándar / longitud de traducción
    """
    result = {}

    if not fasta_path.exists():
        return result

    for rec in SeqIO.parse(fasta_path, "fasta"):
        seq = str(rec.seq).upper()
        if not seq:
            result[rec.id] = pd.NA
            continue
        valid = sum(1 for aa in seq if aa in AA_STANDARD)
        result[rec.id] = round(valid / len(seq), 3)

    return result


def derive_lineage_fields(value):
    """
    Intenta separar la jerarquía reportada por Nextclade.

    Ejemplo conceptual:
      3III_B.3.2
        genotype      = 3III
        major_lineage = 3III_B
        minor_lineage = 3III_B.3.2

    Si la nomenclatura no coincide, conserva el valor disponible
    sin inventar niveles.
    """
    text = "" if pd.isna(value) else str(value).strip()
    if not text:
        return "", "", ""

    genotype = ""
    major = ""
    minor = text

    m = re.match(r"^([^_\.]+)", text)
    if m:
        genotype = m.group(1)

    if "_" in text:
        left, right = text.split("_", 1)
        genotype = left
        major = f"{left}_{right.split('.')[0]}"
    else:
        major = genotype

    return genotype, major, minor


def main():
    args = parse_args()

    metadata_path = Path(args.metadata)
    nextclade_dir = Path(args.nextclade_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    metadata_dir = outdir / "metadata"
    report_dir = outdir / "reports"

    metadata_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    df = read_metadata(metadata_path)

    # Usamos accession como llave común.
    if "accession" not in df.columns:
        raise ValueError("No existe columna 'accession' en metadata etapa 1.")

    all_nc = []

    for ser in ["denv1", "denv2", "denv3", "denv4"]:
        tsv = nextclade_dir / ser / "nextclade.tsv"
        if not tsv.exists():
            print(f"ADVERTENCIA: no existe {tsv}")
            continue

        nc = pd.read_csv(tsv, sep="\t", dtype="string", keep_default_na=False)

        # Nextclade usa seqName como identificador.
        if "seqName" not in nc.columns:
            raise ValueError(f"{tsv} no contiene seqName.")

        nc["accession"] = nc["seqName"].astype("string").str.strip()
        nc["nextclade_serotype_dataset"] = ser
        # Toda secuencia presente en nextclade.tsv fue analizada por Nextclade
        nc["nextclade_analyzed"] = "true"

        # Renombres útiles y consistentes.
        rename = {}
        if "clade" in nc.columns:
            rename["clade"] = "genotype_nextclade"
        if "coverage" in nc.columns:
            rename["coverage"] = "genome_coverage"
        if "qc.overallScore" in nc.columns:
            rename["qc.overallScore"] = "nextclade_qc_score"
        if "qc.overallStatus" in nc.columns:
            rename["qc.overallStatus"] = "nextclade_qc_status"

        nc = nc.rename(columns=rename)

        # ----------------------------------------------------
        # Cobertura por CDS desde las traducciones de Nextclade
        # ----------------------------------------------------
        translations_dir = nextclade_dir / ser / "translations"

        for gene in GENES:
            coverage_map = gene_coverage_from_translation(
                translations_dir / f"{gene}.fasta"
            )
            nc[f"{gene}_coverage"] = nc["accession"].map(coverage_map)

        all_nc.append(nc)

    if all_nc:
        nextclade = pd.concat(all_nc, ignore_index=True, sort=False)
    else:
        nextclade = pd.DataFrame(columns=["accession"])

    # Evitar que columnas originales GISAID con nombres similares se pierdan:
    # solo anexamos campos Nextclade que no sean accession.
    keep_cols = [c for c in nextclade.columns if c != "seqName"]

    merged = df.merge(
        nextclade[keep_cols],
        on="accession",
        how="left",
        suffixes=("", "_nextclade_raw"),
    )

    # Las secuencias de metadata que no aparecen en nextclade.tsv
    # no fueron analizadas por Nextclade.
    merged["nextclade_analyzed"] = (
        merged["nextclade_analyzed"]
        .fillna("false"))

    # --------------------------------------------------------
    # Genotype / lineage derivados de Nextclade
    # --------------------------------------------------------
    if "genotype_nextclade" in merged.columns:
        derived = merged["genotype_nextclade"].apply(derive_lineage_fields)
        merged["genotype"] = [x[0] for x in derived]
        merged["major_lineage"] = [x[1] for x in derived]
        merged["minor_lineage"] = [x[2] for x in derived]
    else:
        merged["genotype"] = ""
        merged["major_lineage"] = ""
        merged["minor_lineage"] = ""

    # --------------------------------------------------------
    # Banderas descriptivas espacio-temporales
    # --------------------------------------------------------
    # Se utilizan las banderas generadas en 01_CURATION.
    # Una secuencia es utilizable si tiene la metadata requerida
    # y además fue analizada por Nextclade.
    # --------------------------------------------------------

    merged["usable_country_level_after_nextclade"] = (
        merged["has_country"].eq("true")
        & merged["has_date"].eq("true")
        & merged["nextclade_analyzed"].eq("true")
    ).map({True: "true", False: "false"})

    merged["usable_division_level_after_nextclade"] = (
        merged["has_division"].eq("true")
        & merged["has_date"].eq("true")
        & merged["nextclade_analyzed"].eq("true")
    ).map({True: "true", False: "false"})

    # --------------------------------------------------------
    # Salida
    # --------------------------------------------------------
    out_csv = metadata_dir / "GISAID_metadata_step3_nextclade.csv"
    out_tsv = metadata_dir / "GISAID_metadata_step3_nextclade.tsv"

    merged.to_csv(out_csv, index=False)
    merged.to_csv(out_tsv, sep="\t", index=False)

    # --------------------------------------------------------
    # Resumen para reporte
    # --------------------------------------------------------
    total = len(merged)

    n_next = int(
        (merged["nextclade_analyzed"] == "true").sum()
    )

    n_country = int(
        (merged["usable_country_level_after_nextclade"] == "true").sum()
    )

    n_div = int(
        (merged["usable_division_level_after_nextclade"] == "true").sum()
    )

    # --------------------------------------------------------
    # Distribución de secuencias de México por serotipo
    # --------------------------------------------------------
    # Se utilizan las columnas normalizadas de 01_CURATION:
    # country y serotype.
    #
    # Se contabilizan todos los registros de México presentes
    # en la metadata. En esta etapa no se eliminan secuencias.
    # --------------------------------------------------------
    mexico = merged[
        merged["country"]
        .fillna("")
        .str.strip()
        .str.lower()
        .isin(["mexico", "méxico"])
    ].copy()

    n_mexico = len(mexico)

    mexico_counts = {}

    for ser in ["DENV1", "DENV2", "DENV3", "DENV4"]:
        mexico_counts[ser] = int(
            mexico["serotype"]
            .fillna("")
            .str.upper()
            .str.replace("-", "", regex=False)
            .eq(ser)
            .sum()
        )

    # --------------------------------------------------------
    # Reporte de integración
    # --------------------------------------------------------
    report = [
        "=" * 78,
        "REPORTE DE INTEGRACIÓN NEXTCLADE - GISAID DENGUE",
        "=" * 78,
        f"Metadata de entrada: {metadata_path.resolve()}",
        f"Directorio Nextclade: {nextclade_dir.resolve()}",
        f"Metadata de salida: {out_tsv.resolve()}",
        "",
        f"Registros metadata etapa 1: {total:,}",
        f"Registros con resultado Nextclade: {n_next:,}",
        f"Sin resultado Nextclade: {total - n_next:,}",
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
        "  " + ", ".join(GENES),
        "",
        "NOTA: ningún registro fue eliminado automáticamente.",
    ]

    report_path = report_dir / "GISAID_merge_nextclade_step3_report.txt"

    report_path.write_text(
        "\n".join(report) + "\n",
        encoding="utf-8",
    )

    print("\n".join(report))
    print(f"\nFinal CSV: {out_csv}")
    print(f"Final TSV: {out_tsv}")
    print(f"Reporte: {report_path}")


if __name__ == "__main__":
    main()
