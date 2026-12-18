#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
05_annotate_qc_ncbi_dengue.py

Etapa 05 - Anotación de calidad genómica para NCBI DENV.

Principio metodológico:
- NO elimina registros de la metadata maestra.
- Clasifica cada secuencia como PASS o WARNING_QC.
- Conserva todas las razones de advertencia cuando falla más de un criterio.
- Genera FASTA derivados únicamente con secuencias PASS para análisis genómicos.
- Conserva las secuencias originales intactas en etapas previas.
- Evalúa la conservación de genotipos/linajes después de considerar solo PASS.

python Code/Curacion/05_annotate_qc_ncbi_dengue.py \
  --input Data/Genomica/NCBI/03_MERGE_NEXTCLADE/metadata/NCBI_metadata_step3_nextclade.tsv \
  --fasta-dir Data/Genomica/NCBI/01_CURATION/fasta \
  --nextclade-dir Data/Genomica/NCBI/02_NEXTCLADE/results \
  --outdir Data/Genomica/NCBI/05_QC_ANNOTATION

Escenario aplicado:
B_Propuesto
    genome_coverage >= 0.95
    fasta_length >= 10000 nt
    ambiguous_nt_fraction <= 0.05
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd


COVERAGE_MIN = 0.95
LENGTH_MIN = 10000
AMBIGUOUS_FRACTION_MAX = 0.05 #N + otras letras no ACGT, como R, Y, S, W, K, M, B, D, H, V
SCENARIO_NAME = "B_Propuesto"


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Anota QC genómico B_Propuesto en metadata NCBI DENV "
            "sin eliminar registros."
        )
    )
    p.add_argument(
        "--input",
        required=True,
        help="TSV integrado de NCBI procedente de 03_MERGE_NEXTCLADE.",
    )
    p.add_argument(
        "--outdir",
        required=True,
        help="Directorio de salida 05_QC_ANNOTATION.",
    )
    p.add_argument(
        "--fasta-dir",
        default=None,
        help=(
            "Directorio opcional con NCBI_denv1.fasta ... NCBI_denv4.fasta. "
            "Si se proporciona, genera FASTA derivados con solo secuencias PASS."
        ),
    )

    p.add_argument(
        "--nextclade-dir",
        default=None,
        help=(
            "Directorio 02_NEXTCLADE/results. "
            "Si se proporciona, genera FASTA de proteínas "
            "a partir de las traducciones de Nextclade, "
            "conservando únicamente secuencias PASS."
        ),
    )
    return p.parse_args()


def find_col(df, candidates, required=True):
    lower = {c.lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate.lower() in lower:
            return lower[candidate.lower()]

    if required:
        raise KeyError(
            "No encontré ninguna de estas columnas: " + ", ".join(candidates)
        )
    return None


def to_num(s):
    return pd.to_numeric(
        s.astype(str).str.replace(",", ".", regex=False),
        errors="coerce",
    )


def pct(n, d):
    return 100 * n / d if d else np.nan


def normalize_serotype(x):
    if pd.isna(x):
        return "MISSING"

    s = (
        str(x)
        .strip()
        .upper()
        .replace("-", "")
        .replace("_", "")
        .replace(" ", "")
    )

    mapping = {
        "1": "DENV1",
        "DENV1": "DENV1",
        "2": "DENV2",
        "DENV2": "DENV2",
        "3": "DENV3",
        "DENV3": "DENV3",
        "4": "DENV4",
        "DENV4": "DENV4",
    }

    return mapping.get(s, str(x).strip())


def clean_classification(x):
    if pd.isna(x):
        return ""

    s = str(x).strip()

    if s.lower() in {
        "",
        "nan",
        "na",
        "n/a",
        "none",
        "null",
        "missing",
        "-",
    }:
        return ""

    return s


def make_warning_reason(row):
    """
    Devuelve TODAS las razones de advertencia separadas por ';'.

    Ejemplos:
        PASS
        LOW_COVERAGE
        SHORT_LENGTH;HIGH_AMBIGUITY
        LOW_COVERAGE;SHORT_LENGTH;HIGH_AMBIGUITY
    """
    reasons = []

    if row["qc_fail_coverage"]:
        if pd.isna(row["_qc_coverage"]):
            reasons.append("MISSING_COVERAGE")
        else:
            reasons.append("LOW_COVERAGE")

    if row["qc_fail_length"]:
        if pd.isna(row["_qc_length"]):
            reasons.append("MISSING_LENGTH")
        else:
            reasons.append("SHORT_LENGTH")

    if row["qc_fail_ambiguous"]:
        if pd.isna(row["_qc_ambiguous_fraction"]):
            reasons.append("MISSING_AMBIGUITY")
        else:
            reasons.append("HIGH_AMBIGUITY")

    return ";".join(reasons) if reasons else "PASS"


def classification_conservation(df):
    """
    Compara la representación de genotipos/linajes en:
        - todos los registros
        - registros PASS

    Importante:
    que una clasificación quede con n_pass = 0 NO elimina su metadata.
    Solo indica que no dispone de una secuencia PASS bajo B_Propuesto.
    """
    levels = [
        ("genotype", "_qc_genotype"),
        ("major_lineage", "_qc_major_lineage"),
        ("minor_lineage", "_qc_minor_lineage"),
    ]

    rows = []

    for level, col in levels:
        if col not in df.columns:
            continue

        valid = df[col].astype(str).str.strip().ne("")

        before = (
            df.loc[valid]
            .groupby(["_qc_serotype", col])
            .size()
            .rename("n_total")
        )

        after = (
            df.loc[valid & df["qc_pass"]]
            .groupby(["_qc_serotype", col])
            .size()
            .rename("n_pass")
        )

        detail = (
            before.to_frame()
            .join(after, how="left")
            .fillna({"n_pass": 0})
            .reset_index()
        )

        detail["n_total"] = detail["n_total"].astype(int)
        detail["n_pass"] = detail["n_pass"].astype(int)
        detail["n_warning_qc"] = detail["n_total"] - detail["n_pass"]

        detail["pass_pct"] = (
            100 * detail["n_pass"] / detail["n_total"]
        )

        detail["warning_qc_pct"] = (
            100 * detail["n_warning_qc"] / detail["n_total"]
        )

        detail["no_pass_sequence"] = detail["n_pass"].eq(0)
        detail["classification_level"] = level

        detail = detail.rename(
            columns={
                "_qc_serotype": "serotype",
                col: "classification",
            }
        )

        rows.append(detail)

    if rows:
        return pd.concat(rows, ignore_index=True)

    return pd.DataFrame()


def fasta_id(header):
    h = header[1:].strip()
    return re.split(r"[\s|]", h, maxsplit=1)[0]


def write_pass_fasta(fasta_path, pass_ids, output_path):
    """
    Crea un FASTA derivado con secuencias PASS.
    El FASTA original nunca se modifica.
    """
    n_total = 0
    n_pass = 0
    n_not_selected = 0

    def write_record(header, seq_lines, fout):
        nonlocal n_total, n_pass, n_not_selected

        if header is None:
            return

        n_total += 1

        fid = fasta_id(header)
        base = fid.split(".")[0]

        if fid in pass_ids or base in pass_ids:
            fout.write(header)
            fout.writelines(seq_lines)
            n_pass += 1
        else:
            n_not_selected += 1

    with open(fasta_path, "r", encoding="utf-8") as fin, open(
        output_path,
        "w",
        encoding="utf-8",
    ) as fout:

        header = None
        seq_lines = []

        for line in fin:
            if line.startswith(">"):
                write_record(header, seq_lines, fout)
                header = line
                seq_lines = []
            else:
                seq_lines.append(line)

        write_record(header, seq_lines, fout)

    return {
        "input_records": n_total,
        "pass_records_written": n_pass,
        "records_not_selected": n_not_selected,
    }


def main():
    args = parse_args()

    input_path = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()

    metadata_dir = outdir / "metadata"

    fasta_dir = outdir / "fasta"
    genomes_dir = fasta_dir / "genomes"
    proteins_dir = fasta_dir / "proteins"

    reports_dir = outdir / "reports"

    metadata_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    genomes_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    proteins_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    reports_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    if not input_path.exists():
        sys.exit(f"ERROR: No existe el archivo: {input_path}")

    # ---------------------------------------------------------
    # 1. Leer metadata integrada
    # ---------------------------------------------------------
    df = pd.read_csv(
        input_path,
        sep="\t",
        dtype=str,
        low_memory=False,
    )

    original_columns = list(df.columns)

    # ---------------------------------------------------------
    # 2. Identificar columnas
    # ---------------------------------------------------------
    c_acc = find_col(
        df,
        ["Accession", "accession", "Accession ID", "seqName"],
    )

    c_ser = find_col(
        df,
        ["serotype", "Serotype", "serotype_curated"],
    )

    c_cov = find_col(
        df,
        ["genome_coverage", "coverage", "nextclade__coverage"],
    )

    c_len = find_col(
        df,
        ["fasta_length", "Length", "length"],
    )

    c_amb = find_col(
        df,
        [
            "ambiguous_nt_fraction",
            "ambiguous_fraction",
            "non_acgt_fraction",
        ],
    )

    c_nf = find_col(
        df,
        ["n_fraction", "N_fraction", "nFraction"],
        required=False,
    )

    c_gen = find_col(
        df,
        ["genotype", "genotype_nextclade", "Genotype", "clade"],
        required=False,
    )

    c_maj = find_col(
        df,
        ["major_lineage", "majorLineage", "major lineage"],
        required=False,
    )

    c_min = find_col(
        df,
        ["minor_lineage", "minorLineage", "minor lineage"],
        required=False,
    )

    # ---------------------------------------------------------
    # 3. Variables internas normalizadas
    # ---------------------------------------------------------
    df["_qc_accession"] = df[c_acc].astype(str).str.strip()
    df["_qc_serotype"] = df[c_ser].map(normalize_serotype)
    df["_qc_coverage"] = to_num(df[c_cov])
    df["_qc_length"] = to_num(df[c_len])
    df["_qc_ambiguous_fraction"] = to_num(df[c_amb])

    if c_nf:
        df["_qc_n_fraction"] = to_num(df[c_nf])

    if c_gen:
        df["_qc_genotype"] = df[c_gen].map(clean_classification)

    if c_maj:
        df["_qc_major_lineage"] = df[c_maj].map(clean_classification)

    if c_min:
        df["_qc_minor_lineage"] = df[c_min].map(clean_classification)

    # ---------------------------------------------------------
    # 4. Aplicar B_Propuesto COMO ANOTACIÓN
    # ---------------------------------------------------------
    df["qc_fail_coverage"] = (
        df["_qc_coverage"].isna()
        | df["_qc_coverage"].lt(COVERAGE_MIN)
    )

    df["qc_fail_length"] = (
        df["_qc_length"].isna()
        | df["_qc_length"].lt(LENGTH_MIN)
    )

    df["qc_fail_ambiguous"] = (
        df["_qc_ambiguous_fraction"].isna()
        | df["_qc_ambiguous_fraction"].gt(
            AMBIGUOUS_FRACTION_MAX
        )
    )

    n_failed_criteria = (
        df["qc_fail_coverage"].astype(int)
        + df["qc_fail_length"].astype(int)
        + df["qc_fail_ambiguous"].astype(int)
    )

    df["qc_fail_multiple"] = n_failed_criteria.gt(1)

    df["qc_pass"] = n_failed_criteria.eq(0)
    df["qc_warning"] = ~df["qc_pass"]

    df["qc_status"] = np.where(
        df["qc_pass"],
        "PASS",
        "WARNING_QC",
    )

    df["qc_warning_reason"] = df.apply(
        make_warning_reason,
        axis=1,
    )

    df["qc_scenario"] = SCENARIO_NAME
    df["qc_coverage_min"] = COVERAGE_MIN
    df["qc_length_min"] = LENGTH_MIN
    df["qc_ambiguous_fraction_max"] = (
        AMBIGUOUS_FRACTION_MAX
    )

    # ---------------------------------------------------------
    # 5. Metadata maestra
    #    IMPORTANTE: se conservan TODOS los registros
    # ---------------------------------------------------------
    audit_cols = [
        "qc_pass",
        "qc_warning",
        "qc_status",
        "qc_warning_reason",
        "qc_fail_coverage",
        "qc_fail_length",
        "qc_fail_ambiguous",
        "qc_fail_multiple",
        "qc_scenario",
        "qc_coverage_min",
        "qc_length_min",
        "qc_ambiguous_fraction_max",
    ]

    export_cols = original_columns + audit_cols

    master_path = (
        metadata_dir / "NCBI_metadata_step5_qc.tsv"
    )

    df[export_cols].to_csv(
        master_path,
        sep="\t",
        index=False,
    )

    # ---------------------------------------------------------
    # 6. Archivo de advertencias para auditoría/web
    # ---------------------------------------------------------
    warning_cols = [
        c_acc,
        c_ser,
    ]

    for optional_col in [c_gen, c_maj, c_min]:
        if optional_col and optional_col not in warning_cols:
            warning_cols.append(optional_col)

    warning_cols += [
        "qc_status",
        "qc_warning_reason",
        "qc_fail_coverage",
        "qc_fail_length",
        "qc_fail_ambiguous",
        "qc_fail_multiple",
    ]

    warning_path = (
        reports_dir / "NCBI_qc_warning_sequences.csv"
    )

    df.loc[
        df["qc_warning"],
        warning_cols,
    ].to_csv(
        warning_path,
        index=False,
    )

    # ---------------------------------------------------------
    # 7. Resumen por serotipo
    # ---------------------------------------------------------
    ser_rows = []

    for ser, sub in df.groupby("_qc_serotype"):
        total = len(sub)
        n_pass = int(sub["qc_pass"].sum())
        n_warning = int(sub["qc_warning"].sum())

        ser_rows.append(
            {
                "serotype": ser,
                "n_total": total,
                "n_pass": n_pass,
                "n_warning_qc": n_warning,
                "pass_pct": pct(n_pass, total),
                "warning_qc_pct": pct(
                    n_warning,
                    total,
                ),
            }
        )

    ser_summary = pd.DataFrame(ser_rows)

    # ---------------------------------------------------------
    # 8. Resumen de motivos QC
    #    Una secuencia puede aparecer en varios criterios.
    # ---------------------------------------------------------
    reason_summary = pd.DataFrame(
        [
            {
                "criterion": "coverage",
                "n_sequences": int(
                    df["qc_fail_coverage"].sum()
                ),
            },
            {
                "criterion": "length",
                "n_sequences": int(
                    df["qc_fail_length"].sum()
                ),
            },
            {
                "criterion": "ambiguity",
                "n_sequences": int(
                    df["qc_fail_ambiguous"].sum()
                ),
            },
            {
                "criterion": "multiple",
                "n_sequences": int(
                    df["qc_fail_multiple"].sum()
                ),
            },
        ]
    )

    n_warning_total = int(df["qc_warning"].sum())

    reason_summary["pct_of_warning_sequences"] = (
        100
        * reason_summary["n_sequences"]
        / max(1, n_warning_total)
    )

    # ---------------------------------------------------------
    # 9. Conservación de diversidad
    # ---------------------------------------------------------
    lineage_detail = classification_conservation(df)

    if lineage_detail.empty:
        diversity_df = pd.DataFrame(
            columns=[
                "classification_level",
                "n_distinct_total",
                "n_distinct_with_pass",
                "n_distinct_without_pass",
                "with_pass_pct",
                "classifications_without_pass",
            ]
        )
    else:
        diversity = []

        for level, sub in lineage_detail.groupby(
            "classification_level"
        ):
            n_total = sub["classification"].nunique()

            n_with_pass = sub.loc[
                sub["n_pass"] > 0,
                "classification",
            ].nunique()

            no_pass_names = sorted(
                sub.loc[
                    sub["no_pass_sequence"],
                    "classification",
                ].unique()
            )

            diversity.append(
                {
                    "classification_level": level,
                    "n_distinct_total": n_total,
                    "n_distinct_with_pass": n_with_pass,
                    "n_distinct_without_pass": len(
                        no_pass_names
                    ),
                    "with_pass_pct": pct(
                        n_with_pass,
                        n_total,
                    ),
                    "classifications_without_pass": (
                        "; ".join(no_pass_names)
                        if no_pass_names
                        else "NONE"
                    ),
                }
            )

        diversity_df = pd.DataFrame(diversity)

    # ---------------------------------------------------------
    # 10. FASTA derivados PASS (opcional)
    # ---------------------------------------------------------
    fasta_rows = []

    if args.fasta_dir:
        source_fasta_dir = Path(
            args.fasta_dir
        ).resolve()

        if not source_fasta_dir.exists():
            print(
                "ADVERTENCIA: Directorio FASTA "
                f"no encontrado: {source_fasta_dir}"
            )
        else:
            pass_ids = set(
                df.loc[
                    df["qc_pass"],
                    "_qc_accession",
                ].astype(str)
            )

            pass_ids |= {
                x.split(".")[0]
                for x in pass_ids
            }

            for serotype in [
                "DENV1",
                "DENV2",
                "DENV3",
                "DENV4",
            ]:
                input_fasta = (
                    source_fasta_dir
                    / f"NCBI_{serotype.lower()}.fasta"
                )
                serotype_pass_dir = (
                    genomes_dir
                    / f"{serotype.lower()}_pass"
                )

                serotype_pass_dir.mkdir(
                    parents=True,
                    exist_ok=True,
                )

                output_fasta = (
                    serotype_pass_dir
                    / f"NCBI_{serotype.lower()}_QC_PASS.fasta"
                )

                if not input_fasta.exists():
                    print(
                        "ADVERTENCIA: FASTA no encontrado: "
                        f"{input_fasta}"
                    )
                    continue

                info = write_pass_fasta(
                    input_fasta,
                    pass_ids,
                    output_fasta,
                )

                info["serotype"] = serotype
                info["input_fasta"] = str(
                    input_fasta
                )
                info["output_fasta"] = str(
                    output_fasta
                )

                fasta_rows.append(info)

    fasta_summary = pd.DataFrame(fasta_rows)

        # ---------------------------------------------------------
    # Proteínas PASS derivadas de Nextclade
    # ---------------------------------------------------------
    protein_rows = []

    if args.nextclade_dir:

        nextclade_dir = Path(
            args.nextclade_dir
        ).resolve()

        if not nextclade_dir.exists():

            print(
                "ADVERTENCIA: Directorio Nextclade "
                f"no encontrado: {nextclade_dir}"
            )

        else:

            for serotype in [
                "DENV1",
                "DENV2",
                "DENV3",
                "DENV4",
            ]:

                # ---------------------------------------------
                # Accessions PASS de este serotipo
                # ---------------------------------------------
                serotype_pass_ids = set(
                    df.loc[
                        (
                            df["qc_pass"]
                            & df["_qc_serotype"].eq(
                                serotype
                            )
                        ),
                        "_qc_accession",
                    ].astype(str)
                )

                # También agregamos la versión sin ".1", ".2",
                # etc., por si los identificadores FASTA
                # difieren en el número de versión.
                serotype_pass_ids |= {
                    accession.split(".")[0]
                    for accession
                    in serotype_pass_ids
                }

                # ---------------------------------------------
                # Carpeta translations de Nextclade
                # ---------------------------------------------
                translations_dir = (
                    nextclade_dir
                    / serotype.lower()
                    / "translations"
                )

                if not translations_dir.exists():

                    print(
                        "ADVERTENCIA: No existe "
                        f"{translations_dir}"
                    )

                    continue

                # ---------------------------------------------
                # Salida de proteínas PASS
                # ---------------------------------------------
                protein_outdir = (
                    proteins_dir
                    / f"{serotype.lower()}_pass"
                )

                protein_outdir.mkdir(
                    parents=True,
                    exist_ok=True,
                )

                # ---------------------------------------------
                # Detectar automáticamente TODOS los FASTA
                # producidos por Nextclade.
                #
                # Así no dependemos de una lista fija de
                # proteínas y conservamos exactamente lo que
                # exista en translations/.
                # ---------------------------------------------
                protein_fastas = sorted(
                    translations_dir.glob("*.fasta")
                )

                if not protein_fastas:

                    print(
                        "ADVERTENCIA: No se encontraron "
                        f"FASTA en {translations_dir}"
                    )

                    continue

                expected_pass = int(
                    (
                        df["qc_pass"]
                        & df["_qc_serotype"].eq(
                            serotype
                        )
                    ).sum()
                )

                for input_protein_fasta in protein_fastas:

                    protein_name = (
                        input_protein_fasta.stem
                    )

                    output_protein_fasta = (
                        protein_outdir
                        / input_protein_fasta.name
                    )

                    info = write_pass_fasta(
                        input_protein_fasta,
                        serotype_pass_ids,
                        output_protein_fasta,
                    )

                    missing_translation = max(
                        0,
                        expected_pass
                        - info[
                            "pass_records_written"
                        ],
                    )

                    protein_rows.append(
                        {
                            "serotype": serotype,
                            "protein": protein_name,
                            "input_records": (
                                info["input_records"]
                            ),
                            "pass_records_written": (
                                info[
                                    "pass_records_written"
                                ]
                            ),
                            "records_not_selected": (
                                info[
                                    "records_not_selected"
                                ]
                            ),
                            "pass_genomes_expected": (
                                expected_pass
                            ),
                            "pass_genomes_without_translation": (
                                missing_translation
                            ),
                            "output_fasta": str(
                                output_protein_fasta
                            ),
                        }
                    )

    protein_summary = pd.DataFrame(
        protein_rows
    )

    # ---------------------------------------------------------
    # 11. Reporte humano
    # ---------------------------------------------------------
    n_total = len(df)
    n_pass = int(df["qc_pass"].sum())
    n_warning = int(df["qc_warning"].sum())

    report = [
        "NCBI DENGUE - ETAPA 05: ANOTACIÓN QC",
        "=" * 72,
        "",
        f"Input: {input_path}",
        f"Escenario aplicado: {SCENARIO_NAME}",
        "",
        "CRITERIOS",
        "-" * 72,
        f"genome_coverage >= {COVERAGE_MIN}",
        f"fasta_length >= {LENGTH_MIN} nt",
        (
        f"Fracción de nucleótidos no A/C/G/T <= "
        f"{AMBIGUOUS_FRACTION_MAX:.2f} "
        f"({AMBIGUOUS_FRACTION_MAX * 100:.1f}%)"
        ),
        "",
        "PRINCIPIO DE ESTA ETAPA",
        "-" * 72,
        (
            "Esta etapa NO elimina registros de la metadata. "
            "Las secuencias que no cumplen uno o más criterios "
            "se conservan y se etiquetan como WARNING_QC."
        ),
        (
            "Los FASTA PASS, cuando se generan, son productos "
            "derivados para análisis genómicos y no sustituyen "
            "los FASTA originales."
        ),
        "",
        "RESUMEN GENERAL",
        "-" * 72,
        f"Registros totales conservados : {n_total:,}",
        (
            f"PASS                       : {n_pass:,} "
            f"({pct(n_pass, n_total):.2f}%)"
        ),
        (
            f"WARNING_QC                 : {n_warning:,} "
            f"({pct(n_warning, n_total):.2f}%)"
        ),
        "",
        "POR SEROTIPO",
        "-" * 72,
        ser_summary.to_string(index=False),
        "",
        "MOTIVOS DE ADVERTENCIA",
        "-" * 72,
        (
            "Nota: una secuencia puede contabilizarse en más "
            "de un criterio."
        ),
        reason_summary.to_string(index=False),
        "",
        "CONSERVACIÓN DE CLASIFICACIONES",
        "-" * 72,
        (
            "Una clasificación sin secuencias PASS NO se elimina "
            "de la metadata; queda disponible para trazabilidad "
            "y análisis espacio-temporal con advertencia QC."
        ),
        diversity_df.to_string(index=False),
    ]

    if not lineage_detail.empty:
        no_pass_detail = lineage_detail.loc[
            lineage_detail["no_pass_sequence"]
        ].copy()

        if not no_pass_detail.empty:
            report += [
                "",
                "CLASIFICACIONES SIN NINGUNA SECUENCIA PASS",
                "-" * 72,
                no_pass_detail.to_string(index=False),
            ]

    if not fasta_summary.empty:
        report += [
            "",
            "FASTA DERIVADOS PARA ANÁLISIS GENÓMICO",
            "-" * 72,
            fasta_summary.to_string(index=False),
        ]

        # ---------------------------------------------------------
    # Resumen de proteínas PASS
    # ---------------------------------------------------------
    if not protein_summary.empty:

        report.extend(
            [
                "",
                "PROTEÍNAS PASS DERIVADAS DE NEXTCLADE",
                "-" * 72,
                (
                    "Las proteínas se obtuvieron de "
                    "02_NEXTCLADE/results/<serotipo>/translations "
                    "y se conservaron únicamente para secuencias "
                    "clasificadas como PASS."
                ),
                "",
                (
                    "pass_genomes_expected corresponde al número "
                    "de genomas PASS del serotipo."
                ),
                (
                    "pass_genomes_without_translation indica "
                    "cuántos genomas PASS no tienen una traducción "
                    "disponible para esa proteína."
                ),
                "",
                protein_summary.to_string(
                    index=False
                ),
            ]
        )

    report_path = (
        reports_dir / "NCBI_qc_step5_report.txt"
    )

    report_path.write_text(
        "\n".join(report),
        encoding="utf-8",
    )

    # ---------------------------------------------------------
    # 12. Resumen en terminal
    # ---------------------------------------------------------
    print("=" * 78)
    print("ETAPA 05 COMPLETADA - NCBI DENGUE")
    print("QC ANNOTATION - NO SE ELIMINARON REGISTROS")
    print("=" * 78)

    print(f"Registros totales : {n_total:,}")
    print(
        f"PASS              : {n_pass:,} "
        f"({pct(n_pass, n_total):.2f}%)"
    )
    print(
        f"WARNING_QC        : {n_warning:,} "
        f"({pct(n_warning, n_total):.2f}%)"
    )

    print("\nResultado por serotipo:")
    print(ser_summary.to_string(index=False))

    print("\nMotivos de advertencia:")
    print(reason_summary.to_string(index=False))

    print("\nMetadata maestra:")
    print(master_path)

    print("\nReporte:")
    print(report_path)

    if args.fasta_dir:
        print("\nFASTA PASS:")
        print(fasta_dir)

    print(f"\nArchivos generados en: {outdir}")


if __name__ == "__main__":
    main()
