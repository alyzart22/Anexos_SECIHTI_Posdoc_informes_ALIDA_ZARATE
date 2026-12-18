#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
01_curate_gisaid_dengue.py

Primera etapa de curación del dataset GISAID de dengue.

OBJETIVO
--------
Tomar:
  1) metadata CSV exportado/unificado de GISAID
  2) FASTA de GISAID

y producir:
  - metadata enriquecido/normalizado, sin eliminar registros
  - FASTA separado por serotipo (DENV1-4) para Nextclade
  - reporte de auditoría

IMPORTANTE
----------
- NO elimina secuencias automáticamente.
- NO reemplaza los metadatos originales de GISAID.
- Conserva las columnas originales.
- Añade columnas normalizadas y métricas calculadas desde el FASTA.
"""

import argparse
import csv
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO


# ============================================================
# 1. CONFIGURACIÓN GENERAL
# ============================================================

VALID_IUPAC = set("ACGTRYSWKMBDHVN")

# Patrones aceptados para normalizar serotipo.
SEROTYPE_PATTERNS = {
    "denv1": [
        r"\bdenv[\s\-_]*1\b",
        r"\bdengue\s+virus\s+(?:type\s*)?1\b",
        r"\bdengue\s+1\b",
    ],
    "denv2": [
        r"\bdenv[\s\-_]*2\b",
        r"\bdengue\s+virus\s+(?:type\s*)?2\b",
        r"\bdengue\s+2\b",
    ],
    "denv3": [
        r"\bdenv[\s\-_]*3\b",
        r"\bdengue\s+virus\s+(?:type\s*)?3\b",
        r"\bdengue\s+3\b",
    ],
    "denv4": [
        r"\bdenv[\s\-_]*4\b",
        r"\bdengue\s+virus\s+(?:type\s*)?4\b",
        r"\bdengue\s+4\b",
    ],
}


# ============================================================
# 2. ARGUMENTOS
# ============================================================

def parse_args():
    p = argparse.ArgumentParser(
        description="Curación inicial de metadata + FASTA GISAID dengue."
    )
    p.add_argument("--metadata", required=True, help="CSV de metadata GISAID.")
    p.add_argument("--fasta", required=True, help="FASTA GISAID.")
    p.add_argument("--outdir", required=True, help="Directorio de salida.")
    return p.parse_args()


# ============================================================
# 3. FUNCIONES DE NORMALIZACIÓN
# ============================================================

def clean_text(value):
    """Convierte NaN/None a cadena vacía y quita espacios laterales."""
    if pd.isna(value):
        return ""
    return str(value).strip()


def normalize_serotype_value(value):
    """
    Normaliza valores explícitos de la columna Serotype.
    Ejemplos:
      DENV1, DENV-1, Dengue virus 1, 1 -> denv1
    """
    text = clean_text(value).lower()
    if not text:
        return ""

    # Caso simple: valor exactamente 1,2,3,4.
    if text in {"1", "2", "3", "4"}:
        return f"denv{text}"

    compact = re.sub(r"[\s\-_]", "", text)
    for n in "1234":
        if compact in {f"denv{n}", f"dengue{n}", f"denguevirus{n}", f"denguevirustype{n}"}:
            return f"denv{n}"

    for serotype, patterns in SEROTYPE_PATTERNS.items():
        for pat in patterns:
            if re.search(pat, text, flags=re.I):
                return serotype

    return ""


def infer_serotype(row):
    """
    Prioridad de inferencia:
      1) Serotype (campo GISAID explícito)
      2) Virus name

    NO usa Genotype para decidir serotipo.
    """
    s = normalize_serotype_value(row.get("Serotype", ""))
    if s:
        return s, "Serotype"

    s = normalize_serotype_value(row.get("Virus name", ""))
    if s:
        return s, "Virus name"

    return "", ""


def normalize_date(value):
    """
    Conserva la precisión temporal real.

    Devuelve:
      date_normalized, date_precision

    Ejemplos:
      2024-08-15 -> day
      2024-08    -> month
      2024       -> year
    """
    text = clean_text(value)
    if not text:
        return "", "missing"

    # YYYY-MM-DD
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}", text):
        return text, "day"

    # YYYY-MM
    if re.fullmatch(r"\d{4}-\d{2}", text):
        return text, "month"

    # YYYY
    if re.fullmatch(r"\d{4}", text):
        return text, "year"

    # Intento de fechas con / o formatos compatibles.
    dt = pd.to_datetime(text, errors="coerce", dayfirst=False)
    if not pd.isna(dt):
        return dt.strftime("%Y-%m-%d"), "day"

    return text, "other"


def parse_location(value, additional_location=""):
    """
    Descompone Location de GISAID en:
      region, country, division, location

    GISAID suele usar:
      Continent / Country / Division / Location

    Ejemplo:
      North America / Mexico / Morelos / Cuernavaca

    Si hay menos niveles, se conservan los disponibles.
    Additional location information se conserva aparte y no se fuerza
    como división/localidad, porque puede ser texto libre.
    """
    text = clean_text(value)
    if not text:
        return "", "", "", ""

    parts = [p.strip() for p in text.split("/") if p.strip()]

    region = parts[0] if len(parts) >= 1 else ""
    country = parts[1] if len(parts) >= 2 else ""
    division = parts[2] if len(parts) >= 3 else ""
    location = parts[3] if len(parts) >= 4 else ""

    # Algunos archivos podrían venir sin región, p.ej. "Mexico / Morelos".
    # Si solo hay 1-3 niveles y el primero no parece una gran región,
    # no inventamos; dejamos la estructura tal cual para revisión posterior.
    return region, country, division, location


def normalize_host(value):
    """
    Normalización descriptiva del host.
    No elimina ni reasigna agresivamente.
    """
    original = clean_text(value)
    text = original.lower()

    if not text:
        return "", "", ""

    human_terms = {"human", "homo sapiens", "homo_sapiens"}
    if text in human_terms or "human" in text or "homo sapiens" in text:
        return "Human", "Homo", "human"

    if "aedes aegypti" in text:
        return original, "Aedes", "mosquito"
    if "aedes albopictus" in text:
        return original, "Aedes", "mosquito"
    if "aedes" in text:
        return original, "Aedes", "mosquito"

    return original, "", "other"


# ============================================================
# 4. LECTURA DEL FASTA Y EMPAREJAMIENTO DE ACCESSION
# ============================================================

def find_accession_in_header(description, known_accessions):
    """
    Busca el Accession ID GISAID dentro del header FASTA.

    Estrategia:
      - compara tokens separados por |, espacios, ;, comas
      - compara token sin caracteres > iniciales
      - fallback: busca accession como substring exacto

    Esto hace el código robusto frente a diferentes formatos de header GISAID.
    """
    desc = description.strip().lstrip(">")

    tokens = re.split(r"[|\s;,]+", desc)
    for token in tokens:
        token = token.strip()
        if token in known_accessions:
            return token

    # Fallback: algunos headers contienen el accession embebido.
    for acc in known_accessions:
        if acc and acc in desc:
            return acc

    return ""


def fasta_metrics(sequence):
    """Calcula métricas básicas de calidad sin aplicar umbrales."""
    seq = str(sequence).upper().replace(" ", "").replace("\n", "")
    length = len(seq)

    sha = hashlib.sha256(seq.encode("utf-8")).hexdigest()

    n_count = seq.count("N")
    ambiguous_count = sum(1 for c in seq if c not in {"A", "C", "G", "T"})
    non_iupac_count = sum(1 for c in seq if c not in VALID_IUPAC)

    return {
        "fasta_length": length,
        "sha256": sha,
        "n_count": n_count,
        "n_fraction": (n_count / length) if length else pd.NA,
        "ambiguous_nt_count": ambiguous_count,
        "ambiguous_nt_fraction": (ambiguous_count / length) if length else pd.NA,
        "non_iupac_nt_count": non_iupac_count,
    }


# ============================================================
# 5. MAIN
# ============================================================

def main():
    args = parse_args()

    metadata_path = Path(args.metadata)
    fasta_path = Path(args.fasta)
    outdir = Path(args.outdir)

    metadata_dir = outdir / "metadata"
    fasta_dir = outdir / "fasta"
    reports_dir = outdir / "reports"

    for d in [metadata_dir, fasta_dir, reports_dir]:
        d.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------------
    # 5.1 Leer metadata CSV de GISAID
    # --------------------------------------------------------
    df = pd.read_csv(metadata_path, dtype="string", keep_default_na=False)

    required = [
        "Accession ID",
        "Virus name",
        "Serotype",
        "Genotype",
        "Lineage",
        "Collection date",
        "Location",
        "Host",
    ]
    missing_required = [c for c in required if c not in df.columns]
    if missing_required:
        raise ValueError(
            "Faltan columnas GISAID esperadas: " + ", ".join(missing_required)
        )

    # ID interno normalizado para usar en todo el pipeline.
    df["accession"] = df["Accession ID"].astype("string").str.strip()

    # Conservar explícitamente los campos GISAID originales importantes.
    df["serotype_gisaid_original"] = df["Serotype"]
    df["genotype_gisaid_original"] = df["Genotype"]
    df["lineage_gisaid_original"] = df["Lineage"]
    df["collection_date_original"] = df["Collection date"]
    df["location_gisaid_original"] = df["Location"]
    df["host_gisaid_original"] = df["Host"]

    # --------------------------------------------------------
    # 5.2 Serotipo
    # --------------------------------------------------------
    inferred = df.apply(infer_serotype, axis=1)
    df["serotype"] = [x[0] for x in inferred]
    df["serotype_source"] = [x[1] for x in inferred]

    # --------------------------------------------------------
    # 5.3 Fechas
    # --------------------------------------------------------
    dates = df["Collection date"].apply(normalize_date)
    df["date"] = [x[0] for x in dates]
    df["date_precision"] = [x[1] for x in dates]

    # Submission date también se conserva normalizada por separado.
    if "Submission date" in df.columns:
        sub_dates = df["Submission date"].apply(normalize_date)
        df["submission_date_normalized"] = [x[0] for x in sub_dates]
        df["submission_date_precision"] = [x[1] for x in sub_dates]

    # --------------------------------------------------------
    # 5.4 Geografía
    # --------------------------------------------------------
    geo = df.apply(
        lambda r: parse_location(
            r.get("Location", ""),
            r.get("Additional location information", "")
        ),
        axis=1,
    )
    df["region"] = [x[0] for x in geo]
    df["country"] = [x[1] for x in geo]
    df["division"] = [x[2] for x in geo]
    df["location"] = [x[3] for x in geo]

    # --------------------------------------------------------
    # 5.5 Host
    # --------------------------------------------------------
    hosts = df["Host"].apply(normalize_host)
    df["host"] = [x[0] for x in hosts]
    df["host_genus"] = [x[1] for x in hosts]
    df["host_type"] = [x[2] for x in hosts]

    # --------------------------------------------------------
    # 5.6 Leer FASTA y cruzarlo con metadata
    # --------------------------------------------------------
    known_accessions = set(df["accession"].dropna().astype(str))
    fasta_records = {}
    fasta_without_metadata = []
    duplicate_fasta_accessions = []

    for record in SeqIO.parse(fasta_path, "fasta"):
        acc = find_accession_in_header(record.description, known_accessions)

        if not acc:
            fasta_without_metadata.append(record.description)
            continue

        if acc in fasta_records:
            duplicate_fasta_accessions.append(acc)

        fasta_records[acc] = {
            "record": record,
            **fasta_metrics(record.seq),
        }

    metadata_accessions = set(df["accession"].astype(str))
    fasta_accessions = set(fasta_records)

    metadata_without_fasta = sorted(metadata_accessions - fasta_accessions)

    # --------------------------------------------------------
    # 5.7 Añadir métricas FASTA con tipos correctos
    # --------------------------------------------------------
    int_cols = [
        "fasta_length",
        "n_count",
        "ambiguous_nt_count",
        "non_iupac_nt_count",
    ]
    float_cols = [
        "n_fraction",
        "ambiguous_nt_fraction",
    ]
    str_cols = ["sha256"]

    for col in int_cols:
        df[col] = pd.Series(pd.NA, index=df.index, dtype="Int64")
    for col in float_cols:
        df[col] = pd.Series(pd.NA, index=df.index, dtype="Float64")
    for col in str_cols:
        df[col] = pd.Series(pd.NA, index=df.index, dtype="string")

    for idx, acc in df["accession"].items():
        info = fasta_records.get(str(acc))
        if info:
            for col in int_cols + float_cols + str_cols:
                df.at[idx, col] = info[col]

    # --------------------------------------------------------
    # 5.8 Duplicación interna por hash
    # --------------------------------------------------------
    hash_counts = Counter(
        x["sha256"] for x in fasta_records.values() if x.get("sha256")
    )

    df["duplicate_hash"] = df["sha256"].apply(
        lambda h: bool(h and pd.notna(h) and hash_counts.get(str(h), 0) > 1)
    )
    df["duplicate_count"] = df["sha256"].apply(
        lambda h: hash_counts.get(str(h), 0) if h and pd.notna(h) else 0
    ).astype("Int64")

    # --------------------------------------------------------
    # 5.9 Flags puramente descriptivos
    # --------------------------------------------------------
    df["has_date"] = df["date"].astype(str).str.len() > 0
    df["has_country"] = df["country"].astype(str).str.len() > 0
    df["has_division"] = df["division"].astype(str).str.len() > 0
    df["has_location"] = df["location"].astype(str).str.len() > 0
    df["has_fasta"] = df["accession"].astype(str).isin(fasta_accessions)

    # --------------------------------------------------------
    # 5.10 Escribir metadata etapa 1
    # --------------------------------------------------------
    metadata_out = metadata_dir / "GISAID_metadata_step1.csv"
    df.to_csv(metadata_out, index=False)

    # También TSV por conveniencia para herramientas bioinformáticas.
    metadata_tsv = metadata_dir / "GISAID_metadata_step1.tsv"
    df.to_csv(metadata_tsv, sep="\t", index=False)

    # --------------------------------------------------------
    # 5.11 Separar FASTA por serotipo para Nextclade
    # --------------------------------------------------------
    outputs = {
        "denv1": [],
        "denv2": [],
        "denv3": [],
        "denv4": [],
    }

    serotype_by_acc = dict(zip(df["accession"].astype(str), df["serotype"]))

    for acc, info in fasta_records.items():
        ser = serotype_by_acc.get(acc, "")
        if ser in outputs:
            record = info["record"]
            # Header estandarizado: solo accession.
            record.id = acc
            record.name = acc
            record.description = acc
            outputs[ser].append(record)

    for ser, records in outputs.items():
        SeqIO.write(records, fasta_dir / f"GISAID_{ser}.fasta", "fasta")

    # --------------------------------------------------------
    # 5.12 Reporte
    # --------------------------------------------------------
    unique_hashes = len(hash_counts)
    duplicated_hashes = sum(1 for _, n in hash_counts.items() if n > 1)

    report = []
    report.append("=" * 72)
    report.append("REPORTE CURACIÓN ETAPA 1 - GISAID DENGUE")
    report.append("=" * 72)
    report.append(f"Registros metadata: {len(df):,}")
    report.append(f"Accessions únicos metadata: {df['accession'].nunique():,}")
    report.append(f"Secuencias FASTA emparejadas: {len(fasta_records):,}")
    report.append(f"Metadata sin FASTA: {len(metadata_without_fasta):,}")
    report.append(f"FASTA sin accession reconocido en metadata: {len(fasta_without_metadata):,}")
    report.append(f"Accessions FASTA repetidos: {len(set(duplicate_fasta_accessions)):,}")
    report.append("")
    report.append("Serotipos:")
    for ser in ["denv1", "denv2", "denv3", "denv4", ""]:
        label = ser if ser else "sin_serotipo"
        report.append(f"  {label}: {(df['serotype'] == ser).sum():,}")
    report.append("")
    report.append("Precisión temporal Collection date:")
    for k, v in df["date_precision"].value_counts(dropna=False).items():
        report.append(f"  {k}: {v:,}")
    report.append("")
    report.append("Geografía:")
    report.append(f"  Con país: {int(df['has_country'].sum()):,}")
    report.append(f"  Con división: {int(df['has_division'].sum()):,}")
    report.append(f"  Con localidad: {int(df['has_location'].sum()):,}")
    report.append("")
    report.append("Duplicación interna FASTA:")
    report.append(f"  Hashes únicos: {unique_hashes:,}")
    report.append(f"  Hashes con >1 accession: {duplicated_hashes:,}")
    report.append("")
    report.append("NOTA: ningún registro fue eliminado automáticamente.")

    report_path = reports_dir / "GISAID_curation_step1_report.txt"
    report_path.write_text("\n".join(report) + "\n", encoding="utf-8")

    (reports_dir / "metadata_without_fasta.txt").write_text(
        "\n".join(metadata_without_fasta) + ("\n" if metadata_without_fasta else ""),
        encoding="utf-8",
    )
    (reports_dir / "fasta_without_metadata.txt").write_text(
        "\n".join(fasta_without_metadata) + ("\n" if fasta_without_metadata else ""),
        encoding="utf-8",
    )

    print("\n".join(report))
    print(f"\nMetadata: {metadata_out}")
    print(f"FASTA por serotipo: {fasta_dir}")


if __name__ == "__main__":
    main()
