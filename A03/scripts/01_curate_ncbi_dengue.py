#!/usr/bin/env python3
"""
01_curate_ncbi_dengue.py
========================

Primera etapa de curación del dataset NCBI de dengue.

OBJETIVO
--------
Partir de:
  1) DENGUE_METADATA_NCBI_26_AGO_2026.tsv
  2) DENGUE_METADATA_NCBI_26_AGO_2026.fasta

y generar una versión INTERMEDIA, sin eliminar registros, que:
  - valide que metadata y FASTA correspondan por accession;
  - conserve todos los metadatos originales;
  - normalice fechas sin inventar precisión temporal;
  - estructure geografía disponible;
  - normalice host de forma conservadora;
  - infiera/valide serotipo con los campos disponibles;
  - calcule SHA-256 y duplicación interna;
  - cuantifique caracteres ambiguos en la secuencia;
  - prepare cuatro FASTA (DENV1-DENV4) para Nextclade;
  - genere un reporte de auditoría.

IMPORTANTE
----------
Este script NO elimina secuencias. La filosofía es "anotar primero, filtrar después".
Los archivos RAW nunca se sobrescriben.
"""

from __future__ import annotations

import argparse
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple

import pandas as pd
from Bio import SeqIO


# ============================================================================
# 1. CONFIGURACIÓN GENERAL
# ============================================================================

VALID_NT = set("ACGT")
IUPAC_NT = set("ACGTRYSWKMBDHVN")

# Nombres estandarizados para los cuatro serotipos.
SEROTYPE_NAMES = {1: "denv1", 2: "denv2", 3: "denv3", 4: "denv4"}


# ============================================================================
# 2. ARGUMENTOS DE LÍNEA DE COMANDOS
# ============================================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Curación inicial de metadata + FASTA NCBI para dengue."
    )
    parser.add_argument("--metadata", required=True, help="TSV original de NCBI Virus")
    parser.add_argument("--fasta", required=True, help="FASTA original de NCBI Virus")
    parser.add_argument(
        "--outdir",
        default="NCBI_CURATION",
        help="Directorio de salida. No debe ser el directorio RAW.",
    )
    return parser.parse_args()


# ============================================================================
# 3. UTILIDADES BÁSICAS
# ============================================================================

def clean_text(value) -> str:
    """Convierte NaN/None a cadena vacía y elimina espacios exteriores."""
    if pd.isna(value):
        return ""
    return str(value).strip()


def bool_text(value: bool) -> str:
    """Representación TSV explícita para booleanos."""
    return "true" if bool(value) else "false"


# ============================================================================
# 4. NORMALIZACIÓN DE FECHAS
# ============================================================================

def normalize_date(raw_value: str) -> Tuple[str, str, bool]:
    """
    Normaliza Collection_Date SIN inventar día/mes.

    Devuelve:
        date_normalized, date_precision, date_parse_ok

    Ejemplos:
        '2007'       -> ('2007', 'year', True)
        '2007-08'    -> ('2007-08', 'month', True)
        '2007-08-21' -> ('2007-08-21', 'day', True)
        '26/10/24'   -> ('2024-10-26', 'day', True)

    Si la fecha no puede interpretarse, se conserva vacía en la columna
    normalizada y el original permanece intacto en Collection_Date.
    """
    value = clean_text(raw_value)
    if not value:
        return "", "missing", False

    # Solo año: no convertir a 1 de enero.
    if re.fullmatch(r"\d{4}", value):
        return value, "year", True

    # Año-mes.
    m = re.fullmatch(r"(\d{4})[-/](\d{1,2})", value)
    if m:
        year, month = int(m.group(1)), int(m.group(2))
        if 1 <= month <= 12:
            return f"{year:04d}-{month:02d}", "month", True

    # ISO completo YYYY-MM-DD.
    m = re.fullmatch(r"(\d{4})-(\d{1,2})-(\d{1,2})", value)
    if m:
        year, month, day = map(int, m.groups())
        try:
            dt = pd.Timestamp(year=year, month=month, day=day)
            return dt.strftime("%Y-%m-%d"), "day", True
        except ValueError:
            return "", "unparsed", False

    # Formato observado en tu archivo: DD/MM/YY o DD/MM/YYYY.
    m = re.fullmatch(r"(\d{1,2})/(\d{1,2})/(\d{2}|\d{4})", value)
    if m:
        day, month, year = map(int, m.groups())
        if year < 100:
            # Regla explícita y reproducible para años de 2 dígitos.
            # 00-30 => 2000-2030; 31-99 => 1931-1999.
            year = 2000 + year if year <= 30 else 1900 + year
        try:
            dt = pd.Timestamp(year=year, month=month, day=day)
            return dt.strftime("%Y-%m-%d"), "day", True
        except ValueError:
            return "", "unparsed", False

    return "", "unparsed", False


# ============================================================================
# 5. NORMALIZACIÓN GEOGRÁFICA
# ============================================================================

def parse_geolocation(country_raw: str, geo_raw: str) -> Tuple[str, str, str, str]:
    """
    Estructura la geografía que NCBI ya proporciona.

    NO usa geocodificación externa y NO inventa coordenadas.

    Estrategia conservadora:
      - country: preferimos la columna Country.
      - Geo_Location suele tener formato 'Country: localidad, division'.
      - division: último componente después de ':' separado por coma.
      - location: componentes anteriores a division.

    Ejemplo:
      Country      = China
      Geo_Location = China: Foshan, Guangdong Province

      country  -> China
      division -> Guangdong Province
      location -> Foshan

    'region' (continente) NO se inventa aquí. Se deja para una tabla de
    geografía controlada/curada posteriormente.
    """
    country = clean_text(country_raw)
    geo = clean_text(geo_raw).strip('"')
    division = ""
    location = ""

    if geo:
        if ":" in geo:
            geo_country, detail = geo.split(":", 1)
            geo_country = geo_country.strip()
            detail = detail.strip()
            if not country:
                country = geo_country

            parts = [p.strip() for p in detail.split(",") if p.strip()]
            if len(parts) == 1:
                # Con un solo detalle no podemos saber con certeza si es
                # estado/provincia o ciudad; lo conservamos como division.
                division = parts[0]
            elif len(parts) >= 2:
                division = parts[-1]
                location = ", ".join(parts[:-1])
        elif not country:
            country = geo

    return "", country, division, location


def spatial_resolution(country: str, division: str, location: str) -> str:
    """Indica la mejor resolución espacial disponible para cada registro."""
    if location:
        return "location"
    if division:
        return "division"
    if country:
        return "country"
    return "missing"


# ============================================================================
# 6. NORMALIZACIÓN DE HOST
# ============================================================================

def normalize_host(raw_host: str) -> Tuple[str, str, str, bool]:
    """
    Genera host, host_genus, host_type e is_lab_host.

    Es conservador: conserva el valor original por separado y solo reconoce
    explícitamente humanos y términos claramente asociados a laboratorio.
    """
    original = clean_text(raw_host)
    low = original.lower()

    lab_terms = ("cell line", "culture", "laboratory", "lab host", "clone")
    is_lab = any(term in low for term in lab_terms)

    if low in {"homo sapiens", "human", "humans"}:
        return "Homo sapiens", "Homo", "human", is_lab

    genus = original.split()[0] if original and " " in original else ""
    host_type = "other" if original else "unknown"
    return original, genus, host_type, is_lab


# ============================================================================
# 7. INFERENCIA Y VALIDACIÓN DE SEROTIPO
# ============================================================================

def extract_serotypes_from_text(text: str) -> set[int]:
    """Busca menciones inequívocas a DENV1-DENV4 en un texto."""
    t = clean_text(text).lower()
    found: set[int] = set()

    # Formas arábigas: dengue virus type 1, DENV-2, dengue3, etc.
    digit_patterns = [
        r"dengue\s+virus\s+(?:type\s*)?([1-4])",
        r"denv[-_ ]?([1-4])",
        r"dengue[-_ ]?([1-4])",
    ]
    for pattern in digit_patterns:
        for match in re.findall(pattern, t, flags=re.IGNORECASE):
            found.add(int(match))

    # NCBI también contiene nombres históricos como "dengue virus type I".
    roman_map = {"i": 1, "ii": 2, "iii": 3, "iv": 4}
    for match in re.findall(r"dengue\s+virus\s+type\s+(i{1,3}|iv)\b", t, flags=re.IGNORECASE):
        value = roman_map.get(match.lower())
        if value:
            found.add(value)

    return found


def infer_serotype(row: pd.Series) -> Tuple[str, str, bool, str]:
    """
    Infere serotipo usando varios campos de NCBI y registra trazabilidad.

    Prioridad:
      1) Organism_Name
      2) GenBank_Title
      3) Isolate

    IMPORTANTE: NO usamos la columna Genotype para inferir serotipo. En dengue,
    valores como 1, 2, 3 o 4 dentro de Genotype pueden representar genotipos
    dentro de un serotipo y producir asignaciones falsas.

    También detecta conflictos entre los campos textuales usados.
    """
    evidence: Dict[str, set[int]] = {}
    for field in ["Organism_Name", "GenBank_Title", "Isolate"]:
        vals = extract_serotypes_from_text(row.get(field, ""))
        if vals:
            evidence[field] = vals

    all_values = set().union(*evidence.values()) if evidence else set()
    conflict = len(all_values) > 1

    if not evidence:
        return "", "", False, ""

    for field in ["Organism_Name", "GenBank_Title", "Isolate"]:
        vals = evidence.get(field, set())
        if len(vals) == 1:
            value = next(iter(vals))
            details = ";".join(
                f"{k}:{','.join(map(str, sorted(v)))}" for k, v in evidence.items()
            )
            return SEROTYPE_NAMES[value], field, conflict, details

    return "", "", conflict, ""


# ============================================================================
# 8. LECTURA Y ANÁLISIS DEL FASTA
# ============================================================================

def load_fasta(fasta_path: Path) -> Dict[str, dict]:
    """
    Lee el FASTA y calcula métricas por accession.

    La llave es record.id; con tu FASTA corresponde a accession.version,
    por ejemplo PZ770275.1.
    """
    records: Dict[str, dict] = {}

    for record in SeqIO.parse(str(fasta_path), "fasta"):
        accession = record.id.strip()
        seq = str(record.seq).upper().replace(" ", "").replace("\n", "")

        if accession in records:
            raise ValueError(f"FASTA contiene el accession repetido: {accession}")

        sha = hashlib.sha256(seq.encode("ascii")).hexdigest()
        non_acgt = sum(base not in VALID_NT for base in seq)
        n_count = seq.count("N")
        non_iupac = sum(base not in IUPAC_NT for base in seq)

        records[accession] = {
            "sequence": seq,
            "fasta_length": len(seq),
            "sha256": sha,
            "ambiguous_nt_count": non_acgt,
            "ambiguous_nt_fraction": (non_acgt / len(seq)) if seq else 0.0,
            "n_count": n_count,
            "n_fraction": (n_count / len(seq)) if seq else 0.0,
            "non_iupac_nt_count": non_iupac,
        }

    return records


# ============================================================================
# 9. ESCRITURA DE FASTA PARA NEXTCLADE
# ============================================================================

def write_wrapped_sequence(handle, sequence: str, width: int = 80) -> None:
    """Escribe una secuencia FASTA en líneas de longitud fija."""
    for i in range(0, len(sequence), width):
        handle.write(sequence[i:i + width] + "\n")


def write_nextclade_fastas(df: pd.DataFrame, seqs: Dict[str, dict], outdir: Path) -> dict:
    """Genera un FASTA por serotipo. No elimina duplicados por hash."""
    fasta_dir = outdir / "fasta"
    fasta_dir.mkdir(parents=True, exist_ok=True)

    counts = {}
    for serotype in ["denv1", "denv2", "denv3", "denv4"]:
        path = fasta_dir / f"NCBI_{serotype}.fasta"
        subset = df[df["serotype"] == serotype]
        written = 0
        with path.open("w", encoding="utf-8") as handle:
            for accession in subset["accession"].astype(str):
                info = seqs.get(accession)
                if not info:
                    continue
                # Header deliberadamente simple: Nextclade devolverá seqName=accession.
                handle.write(f">{accession}\n")
                write_wrapped_sequence(handle, info["sequence"])
                written += 1
        counts[serotype] = written

    return counts


# ============================================================================
# 10. REPORTE DE AUDITORÍA
# ============================================================================

def percentage(n: int, total: int) -> str:
    return f"{(100.0 * n / total):.2f}%" if total else "0.00%"


def write_report(
    df: pd.DataFrame,
    fasta_records: Dict[str, dict],
    fasta_only: set[str],
    metadata_only: set[str],
    serotype_fasta_counts: dict,
    outpath: Path,
) -> None:
    total = len(df)
    hash_counts = df.loc[df["has_sequence"] == "true", "sha256"].value_counts()
    duplicated_hashes = int((hash_counts > 1).sum())
    duplicated_records = int(hash_counts[hash_counts > 1].sum())

    lines = [
        "=" * 78,
        "REPORTE DE CURACIÓN NCBI DENGUE - ETAPA 1",
        "=" * 78,
        f"Registros metadata: {total:,}",
        f"Secuencias FASTA: {len(fasta_records):,}",
        f"Accessions metadata únicos: {df['accession'].nunique():,}",
        f"Metadata sin FASTA: {len(metadata_only):,}",
        f"FASTA sin metadata: {len(fasta_only):,}",
        "",
        "--- DUPLICACIÓN POR SECUENCIA EXACTA ---",
        f"Hashes SHA-256 únicos: {df.loc[df['has_sequence']=='true', 'sha256'].nunique():,}",
        f"Hashes con >1 accession: {duplicated_hashes:,}",
        f"Registros involucrados en hashes duplicados: {duplicated_records:,}",
        "",
        "--- FECHA DE COLECCIÓN ---",
    ]

    for precision in ["day", "month", "year", "unparsed", "missing"]:
        n = int((df["date_precision"] == precision).sum())
        lines.append(f"{precision:>10}: {n:>6,}  ({percentage(n, total)})")

    lines += ["", "--- GEOGRAFÍA ---"]
    for col in ["has_country", "has_division", "has_location"]:
        n = int((df[col] == "true").sum())
        lines.append(f"{col:>16}: {n:>6,}  ({percentage(n, total)})")

    lines += ["", "--- SEROTIPO INFERIDO ---"]
    for serotype in ["denv1", "denv2", "denv3", "denv4", ""]:
        n = int((df["serotype"] == serotype).sum())
        label = serotype if serotype else "sin_asignar"
        lines.append(f"{label:>12}: {n:>6,}  ({percentage(n, total)})")
    conflicts = int((df["serotype_conflict"] == "true").sum())
    lines.append(f"Conflictos de serotipo: {conflicts:,}")

    lines += ["", "--- FASTA PREPARADOS PARA NEXTCLADE ---"]
    for k, v in serotype_fasta_counts.items():
        lines.append(f"{k}: {v:,}")

    lines += ["", "--- SECUENCIA ---"]
    n_ambig = int((pd.to_numeric(df["ambiguous_nt_count"], errors="coerce").fillna(0) > 0).sum())
    n_non_iupac = int((pd.to_numeric(df["non_iupac_nt_count"], errors="coerce").fillna(0) > 0).sum())
    n_length_mismatch = int((df["length_matches_fasta"] == "false").sum())
    lines.append(f"Secuencias con caracteres no A/C/G/T: {n_ambig:,}")
    lines.append(f"Secuencias con caracteres fuera del alfabeto IUPAC: {n_non_iupac:,}")
    lines.append(f"Length TSV != longitud FASTA: {n_length_mismatch:,}")

    outpath.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ============================================================================
# 11. PROGRAMA PRINCIPAL
# ============================================================================

def main() -> None:
    args = parse_args()
    metadata_path = Path(args.metadata).resolve()
    fasta_path = Path(args.fasta).resolve()
    outdir = Path(args.outdir).resolve()

    metadata_dir = outdir / "metadata"
    report_dir = outdir / "reports"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------------
    # 11.1 Leer metadata como texto para no perder formatos originales.
    # ------------------------------------------------------------------------
    df = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False)

    if "Accession" not in df.columns:
        raise ValueError("El TSV no contiene la columna obligatoria 'Accession'.")

    # Conservar TODAS las columnas originales y añadir nuevas columnas al final.
    df["accession"] = df["Accession"].map(clean_text)
    df["accession_base"] = df["accession"].str.replace(r"\.\d+$", "", regex=True)
    df["accession_version"] = df["accession"].str.extract(r"\.(\d+)$", expand=False).fillna("")
    df["strain"] = df.get("Isolate", "").map(clean_text) if "Isolate" in df.columns else df["accession"]
    df.loc[df["strain"] == "", "strain"] = df.loc[df["strain"] == "", "accession"]

    # ------------------------------------------------------------------------
    # 11.2 Fechas: normalizar y registrar precisión.
    # ------------------------------------------------------------------------
    date_results = df.get("Collection_Date", pd.Series([""] * len(df))).map(normalize_date)
    df["date"] = [x[0] for x in date_results]
    df["date_precision"] = [x[1] for x in date_results]
    df["date_parse_ok"] = [bool_text(x[2]) for x in date_results]
    df["has_date"] = [bool_text(bool(x)) for x in df["date"]]

    # Fecha de liberación: se normaliza por separado, pero su precisión no es
    # una variable epidemiológica de colección.
    release_results = df.get("Release_Date", pd.Series([""] * len(df))).map(normalize_date)
    df["date_released"] = [x[0] for x in release_results]

    # ------------------------------------------------------------------------
    # 11.3 Geografía.
    # ------------------------------------------------------------------------
    geo_results = [
        parse_geolocation(row.get("Country", ""), row.get("Geo_Location", ""))
        for _, row in df.iterrows()
    ]
    df["region"] = [x[0] for x in geo_results]  # intencionalmente vacío en etapa 1
    df["country"] = [x[1] for x in geo_results]
    df["division"] = [x[2] for x in geo_results]
    df["location"] = [x[3] for x in geo_results]
    df["spatial_resolution"] = [
        spatial_resolution(c, d, l)
        for c, d, l in zip(df["country"], df["division"], df["location"])
    ]
    df["has_country"] = [bool_text(bool(x)) for x in df["country"]]
    df["has_division"] = [bool_text(bool(x)) for x in df["division"]]
    df["has_location"] = [bool_text(bool(x)) for x in df["location"]]

    # ------------------------------------------------------------------------
    # 11.4 Host.
    # ------------------------------------------------------------------------
    host_results = df.get("Host", pd.Series([""] * len(df))).map(normalize_host)
    df["host"] = [x[0] for x in host_results]
    df["host_genus"] = [x[1] for x in host_results]
    df["host_type"] = [x[2] for x in host_results]
    df["is_lab_host"] = [bool_text(x[3]) for x in host_results]

    # ------------------------------------------------------------------------
    # 11.5 Serotipo.
    # ------------------------------------------------------------------------
    serotype_results = df.apply(infer_serotype, axis=1)
    df["serotype"] = [x[0] for x in serotype_results]
    df["serotype_source"] = [x[1] for x in serotype_results]
    df["serotype_conflict"] = [bool_text(x[2]) for x in serotype_results]
    df["serotype_evidence"] = [x[3] for x in serotype_results]

    # Conservar explícitamente los valores originales útiles para comparación.
    df["genotype_ncbi_original"] = df.get("Genotype", "")
    df["nuc_completeness_original"] = df.get("Nuc_Completeness", "")

    # ------------------------------------------------------------------------
    # 11.6 Leer FASTA y cruzar por accession.
    # ------------------------------------------------------------------------
    fasta_records = load_fasta(fasta_path)
    metadata_accessions = set(df["accession"])
    fasta_accessions = set(fasta_records)
    metadata_only = metadata_accessions - fasta_accessions
    fasta_only = fasta_accessions - metadata_accessions


    # ------------------------------------------------------------------------
    # Añadir al metadata las métricas calculadas directamente desde el FASTA.
    #
    # IMPORTANTE:
    # No inicializamos todas las columnas con "", porque pandas moderno
    # interpreta entonces que son exclusivamente de tipo string.
    # Algunas métricas son enteros o números decimales.
    # ------------------------------------------------------------------------

    # Columnas numéricas enteras
    integer_columns = [
        "fasta_length",
        "ambiguous_nt_count",
        "n_count",
        "non_iupac_nt_count",
    ]

    # Columnas numéricas decimales
    float_columns = [
        "ambiguous_nt_fraction",
        "n_fraction",
    ]

    # Columna de texto
    string_columns = [
        "sha256",
    ]

    # Inicializar cada columna con el tipo de dato correcto.
    # Int64 permite enteros y valores faltantes (<NA>).
    for col in integer_columns:
        df[col] = pd.Series(pd.NA, index=df.index, dtype="Int64")

    # Float64 permite decimales y valores faltantes.
    for col in float_columns:
        df[col] = pd.Series(pd.NA, index=df.index, dtype="Float64")

    # SHA-256 sí es una cadena de texto.
    for col in string_columns:
        df[col] = pd.Series(pd.NA, index=df.index, dtype="string")


    # ------------------------------------------------------------------------
    # Incorporar las métricas del FASTA a cada accession del metadata.
    # ------------------------------------------------------------------------

    for idx, accession in df["accession"].items():

        # Buscar la secuencia correspondiente al accession.
        info = fasta_records.get(accession)

        # Si existe la secuencia, agregar sus métricas.
        if info:

            df.at[idx, "fasta_length"] = info["fasta_length"]

            df.at[idx, "sha256"] = info["sha256"]

            df.at[idx, "ambiguous_nt_count"] = info["ambiguous_nt_count"]

            df.at[idx, "ambiguous_nt_fraction"] = info["ambiguous_nt_fraction"]

            df.at[idx, "n_count"] = info["n_count"]

            df.at[idx, "n_fraction"] = info["n_fraction"]

            df.at[idx, "non_iupac_nt_count"] = info["non_iupac_nt_count"]
        #-------------------------------    

    df["has_sequence"] = [bool_text(a in fasta_records) for a in df["accession"]]

    # Comparar longitud declarada por NCBI con longitud real en FASTA.
    length_metadata = pd.to_numeric(df.get("Length", ""), errors="coerce")
    length_fasta = pd.to_numeric(df["fasta_length"], errors="coerce")
    length_match = (length_metadata == length_fasta) & length_metadata.notna() & length_fasta.notna()
    df["length_matches_fasta"] = [bool_text(x) for x in length_match]

    # ------------------------------------------------------------------------
    # 11.7 Duplicación exacta por SHA-256.
    # ------------------------------------------------------------------------
    valid_hashes = [x for x in df["sha256"] if clean_text(x)]
    hash_counts = Counter(valid_hashes)
    df["duplicate_hash"] = [
        bool_text(bool(h) and hash_counts.get(h, 0) > 1) for h in df["sha256"]
    ]
    df["duplicate_count"] = [hash_counts.get(h, 0) if h else 0 for h in df["sha256"]]

    # ------------------------------------------------------------------------
    # 11.8 Flags útiles para la futura integración espacio-temporal.
    # NO son filtros finales del modelo.
    # ------------------------------------------------------------------------
    df["is_complete_label"] = [
        bool_text(clean_text(x).lower() == "complete")
        for x in df.get("Nuc_Completeness", pd.Series([""] * len(df)))
    ]
    df["usable_country_level"] = [
        bool_text(hd == "true" and hc == "true" and hs == "true")
        for hd, hc, hs in zip(df["has_date"], df["has_country"], df["has_sequence"])
    ]
    df["usable_division_level"] = [
        bool_text(hd == "true" and hdv == "true" and hs == "true")
        for hd, hdv, hs in zip(df["has_date"], df["has_division"], df["has_sequence"])
    ]

    # ------------------------------------------------------------------------
    # 11.9 FASTA por serotipo para Nextclade.
    # ------------------------------------------------------------------------
    serotype_fasta_counts = write_nextclade_fastas(df, fasta_records, outdir)

    # ------------------------------------------------------------------------
    # 11.10 Guardar metadata intermedia.
    # ------------------------------------------------------------------------
    output_metadata = metadata_dir / "NCBI_metadata_step1.tsv"
    df.to_csv(output_metadata, sep="\t", index=False)

    # Guardar listas de discrepancias para trazabilidad, incluso si están vacías.
    (report_dir / "metadata_without_fasta.txt").write_text(
        "\n".join(sorted(metadata_only)) + ("\n" if metadata_only else ""), encoding="utf-8"
    )
    (report_dir / "fasta_without_metadata.txt").write_text(
        "\n".join(sorted(fasta_only)) + ("\n" if fasta_only else ""), encoding="utf-8"
    )

    report_path = report_dir / "NCBI_curation_step1_report.txt"
    write_report(
        df, fasta_records, fasta_only, metadata_only, serotype_fasta_counts, report_path
    )

    print("\nETAPA 1 COMPLETADA")
    print(f"Metadata curada: {output_metadata}")
    print(f"FASTA para Nextclade: {outdir / 'fasta'}")
    print(f"Reporte: {report_path}")
    print("No se eliminó ningún registro.")


if __name__ == "__main__":
    main()
