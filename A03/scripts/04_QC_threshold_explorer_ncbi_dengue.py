#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
QC_THRESHOLD_EXPLORER_NCBI_DENGUE.py

Explora umbrales de control de calidad para genomas de DENV sin eliminar
secuencias automáticamente.

Evalúa:
  1) Cobertura genómica mínima
  2) Longitud mínima
  3) Fracción máxima de nucleótidos ambiguos (cualquier carácter distinto de A/C/G/T)
  4) Escenarios combinados
  5) Pérdida total y pérdida por serotipo
  6) Solapamiento entre motivos de exclusión
  7) Conservación de diversidad genómica: genotipos, major lineages y minor lineages
  8) Identificación de clasificaciones que desaparecerían después de cada escenario

Entrada esperada:
    03_MERGE_NEXTCLADE/metadata/NCBI_metadata_step3_nextclade.tsv

Esta etapa explora posibles umbrales de control de calidad.
No elimina secuencias ni modifica el archivo de entrada.

Columnas principales:
    serotype
    genome_coverage
    fasta_length
    ambiguous_nt_fraction
    n_fraction  # descriptiva; no se usa para filtrar

Uso:
    python Code/Curacion/04_QC_threshold_explorer_ncbi_dengue.py \
        --input Data/Genomica/NCBI/03_MERGE_NEXTCLADE/metadata/NCBI_metadata_step3_nextclade.tsv \
        --outdir Data/Genomica/NCBI/04_QC_THRESHOLD_EXPLORATION

No modifica el archivo original.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import math
import sys

import numpy as np
import pandas as pd

try:
    import matplotlib.pyplot as plt
    HAS_MATPLOTLIB = True
except Exception:
    HAS_MATPLOTLIB = False


# ---------------------------------------------------------------------
# UMBRALES A EXPLORAR
# ---------------------------------------------------------------------

COVERAGE_THRESHOLDS = [
    0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.975, 0.98, 0.985, 0.99
]

LENGTH_THRESHOLDS = [
    8000, 9000, 9500, 9800, 10000, 10200, 10400, 10500, 10600
]

# ambiguous_nt_fraction es proporción: 0.01 = 1 % de caracteres distintos de A/C/G/T
AMBIGUOUS_MAX_THRESHOLDS = [
    0.000, 0.001, 0.0025, 0.005, 0.010, 0.020, 0.050, 0.100
]

# Escenarios comparativos. NO significan que alguno sea automáticamente
# el criterio definitivo.
'''COMBINED_SCENARIOS = {
    "A_Propuesto":   {"coverage_min": 0.95, "length_min": 10000, "ambiguous_max": 0.050},
    "A_lenient":   {"coverage_min": 0.95, "length_min": 10000, "ambiguous_max": 0.020},
    #"B_balanced":  {"coverage_min": 0.97, "length_min": 10000, "ambiguous_max": 0.010},
    "C_balanced2": {"coverage_min": 0.97, "length_min": 10400, "ambiguous_max": 0.010}
    #"D_strict":    {"coverage_min": 0.98, "length_min": 10400, "ambiguous_max": 0.005},
    #"E_strict2":   {"coverage_min": 0.99, "length_min": 10500, "ambiguous_max": 0.005},
}'''

COMBINED_SCENARIOS = {
    "A_Laxo": {
        "coverage_min": 0.90,
        "length_min": 9500,
        "ambiguous_max": 0.05,
    },
    "B_Propuesto": {
        "coverage_min": 0.95,
        "length_min": 10000,
        "ambiguous_max": 0.05,
    },
    "C_Estricto": {
        "coverage_min": 0.98,
        "length_min": 10500,
        "ambiguous_max": 0.01,
    },
}
# ---------------------------------------------------------------------
# UTILIDADES
# ---------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Explorador de umbrales QC para metadatos/genomas DENV de NCBI."
    )
    p.add_argument("--input", required=True, help="TSV curado de NCBI")
    p.add_argument(
        "--outdir",
        default="QC_threshold_NCBI",
        help="Directorio de salida (default: QC_threshold_NCBI)"
    )
    return p.parse_args()


def find_col(df: pd.DataFrame, candidates: list[str]) -> str:
    """Encuentra una columna ignorando mayúsculas/minúsculas."""
    lower = {c.lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate.lower() in lower:
            return lower[candidate.lower()]
    raise KeyError(
        "No encontré ninguna de estas columnas: "
        + ", ".join(candidates)
    )


def find_optional_col(df: pd.DataFrame, candidates: list[str]) -> str | None:
    """Encuentra una columna opcional ignorando mayúsculas/minúsculas."""
    lower = {c.lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate.lower() in lower:
            return lower[candidate.lower()]
    return None


def clean_classification(x) -> str:
    """Normaliza valores vacíos de genotipo/linaje sin alterar la etiqueta biológica."""
    if pd.isna(x):
        return ""
    s = str(x).strip()
    if s.lower() in {"", "nan", "na", "n/a", "none", "null", "missing", "-"}:
        return ""
    return s


def classification_diversity(df: pd.DataFrame, pass_mask: pd.Series,
                              class_col: str, level_name: str,
                              scenario: str) -> tuple[dict, pd.DataFrame]:
    """
    Compara diversidad antes/después del QC para un nivel de clasificación.
    Un linaje se considera 'perdido' solo si tenía >=1 secuencia al inicio
    y 0 secuencias entre las secuencias que pasan el escenario.
    """
    valid = df[class_col].astype(str).str.strip().ne("")
    before = df.loc[valid].groupby(["SEROTYPE_QC", class_col]).size().rename("n_before")
    after = df.loc[valid & pass_mask].groupby(["SEROTYPE_QC", class_col]).size().rename("n_after")

    detail = before.to_frame().join(after, how="left").fillna({"n_after": 0}).reset_index()
    detail["n_before"] = detail["n_before"].astype(int)
    detail["n_after"] = detail["n_after"].astype(int)
    detail["n_removed"] = detail["n_before"] - detail["n_after"]
    detail["removed_pct_within_classification"] = np.where(
        detail["n_before"] > 0,
        100 * detail["n_removed"] / detail["n_before"],
        np.nan
    )
    detail["lost_completely"] = detail["n_after"].eq(0)
    detail["scenario"] = scenario
    detail["classification_level"] = level_name
    detail = detail.rename(columns={class_col: "classification"})

    total_before = int(detail["classification"].nunique()) if not detail.empty else 0
    retained_names = set(detail.loc[detail["n_after"] > 0, "classification"])
    lost_names = sorted(set(detail.loc[detail["lost_completely"], "classification"]))

    summary = {
        "scenario": scenario,
        "classification_level": level_name,
        "n_distinct_before": total_before,
        "n_distinct_after": len(retained_names),
        "n_distinct_lost": len(lost_names),
        "diversity_retained_pct": pct(len(retained_names), total_before),
        "lost_classifications": "; ".join(lost_names) if lost_names else "NONE",
    }
    return summary, detail


def to_numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(
        series.astype(str).str.replace(",", ".", regex=False),
        errors="coerce"
    )


def normalize_serotype(x) -> str:
    if pd.isna(x):
        return "MISSING"
    s = str(x).strip().upper().replace("-", "").replace("_", "").replace(" ", "")
    mapping = {
        "1": "DENV1", "DENV1": "DENV1", "DENGUEVIRUS1": "DENV1",
        "2": "DENV2", "DENV2": "DENV2", "DENGUEVIRUS2": "DENV2",
        "3": "DENV3", "DENV3": "DENV3", "DENGUEVIRUS3": "DENV3",
        "4": "DENV4", "DENV4": "DENV4", "DENGUEVIRUS4": "DENV4",
    }
    return mapping.get(s, str(x).strip())


def pct(n, d):
    return 100.0 * n / d if d else np.nan


def describe_metric(s: pd.Series, metric: str) -> dict:
    x = s.dropna()
    out = {
        "metric": metric,
        "n_total": len(s),
        "n_numeric": len(x),
        "n_missing": s.isna().sum(),
        "missing_pct": pct(s.isna().sum(), len(s)),
    }
    if len(x):
        qs = x.quantile([0, .01, .05, .10, .25, .50, .75, .90, .95, .99, 1])
        out.update({
            "mean": x.mean(),
            "sd": x.std(),
            "min": qs.loc[0],
            "p01": qs.loc[.01],
            "p05": qs.loc[.05],
            "p10": qs.loc[.10],
            "p25": qs.loc[.25],
            "median": qs.loc[.50],
            "p75": qs.loc[.75],
            "p90": qs.loc[.90],
            "p95": qs.loc[.95],
            "p99": qs.loc[.99],
            "max": qs.loc[1],
        })
    return out


def serotype_baseline(df: pd.DataFrame) -> pd.DataFrame:
    b = (
        df.groupby("SEROTYPE_QC", dropna=False)
          .size()
          .rename("baseline_n")
          .reset_index()
    )
    b["baseline_pct_dataset"] = 100 * b["baseline_n"] / len(df)
    return b


def threshold_scan(
    df: pd.DataFrame,
    metric_col: str,
    thresholds: list[float],
    mode: str,
    metric_name: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    mode='min': PASS si valor >= threshold
    mode='max': PASS si valor <= threshold

    Los valores faltantes se contabilizan aparte y se consideran FAIL
    en la evaluación conservadora.
    """
    total = len(df)
    baseline = df.groupby("SEROTYPE_QC").size().to_dict()

    overall_rows = []
    ser_rows = []

    for t in thresholds:
        v = df[metric_col]
        missing = v.isna()

        if mode == "min":
            pass_mask = v.ge(t) & ~missing
        elif mode == "max":
            pass_mask = v.le(t) & ~missing
        else:
            raise ValueError("mode debe ser 'min' o 'max'")

        fail_mask = ~pass_mask

        overall_rows.append({
            "metric": metric_name,
            "threshold": t,
            "rule": f"{metric_name} {'>=' if mode == 'min' else '<='} {t}",
            "total_n": total,
            "pass_n": int(pass_mask.sum()),
            "pass_pct": pct(pass_mask.sum(), total),
            "fail_n": int(fail_mask.sum()),
            "fail_pct": pct(fail_mask.sum(), total),
            "missing_n": int(missing.sum()),
            "missing_pct": pct(missing.sum(), total),
        })

        for ser, n0 in sorted(baseline.items()):
            idx = df["SEROTYPE_QC"].eq(ser)
            n_fail = int((fail_mask & idx).sum())
            n_pass = int((pass_mask & idx).sum())
            ser_rows.append({
                "metric": metric_name,
                "threshold": t,
                "serotype": ser,
                "baseline_n": int(n0),
                "pass_n": n_pass,
                "fail_n": n_fail,
                "loss_pct_within_serotype": pct(n_fail, n0),
                "share_of_all_failures_pct": pct(n_fail, fail_mask.sum()),
            })

    return pd.DataFrame(overall_rows), pd.DataFrame(ser_rows)


def evaluate_scenario(df: pd.DataFrame, name: str, params: dict) -> tuple[dict, list[dict], pd.DataFrame]:
    cov = df["QC_COVERAGE"]
    leng = df["QC_LENGTH"]
    af = df["QC_AMBIGUOUS_FRACTION"]

    fail_cov = cov.isna() | cov.lt(params["coverage_min"])
    fail_len = leng.isna() | leng.lt(params["length_min"])
    fail_ambiguous = af.isna() | af.gt(params["ambiguous_max"])

    fail_any = fail_cov | fail_len | fail_ambiguous
    pass_all = ~fail_any

    overall = {
        "scenario": name,
        "coverage_min": params["coverage_min"],
        "length_min": params["length_min"],
        "ambiguous_fraction_max": params["ambiguous_max"],
        "n_total": len(df),
        "n_pass": int(pass_all.sum()),
        "pass_pct": pct(pass_all.sum(), len(df)),
        "n_fail": int(fail_any.sum()),
        "fail_pct": pct(fail_any.sum(), len(df)),
        "fail_coverage_n": int(fail_cov.sum()),
        "fail_length_n": int(fail_len.sum()),
        "fail_ambiguous_fraction_n": int(fail_ambiguous.sum()),
        "fail_only_coverage_n": int((fail_cov & ~fail_len & ~fail_ambiguous).sum()),
        "fail_only_length_n": int((~fail_cov & fail_len & ~fail_ambiguous).sum()),
        "fail_only_ambiguous_fraction_n": int((~fail_cov & ~fail_len & fail_ambiguous).sum()),
        "fail_multiple_criteria_n": int(
            ((fail_cov.astype(int) + fail_len.astype(int) + fail_ambiguous.astype(int)) >= 2).sum()
        ),
    }

    ser_rows = []
    for ser, sub in df.groupby("SEROTYPE_QC", dropna=False):
        idx = sub.index
        f = fail_any.loc[idx]
        fc = fail_cov.loc[idx]
        fl = fail_len.loc[idx]
        fa = fail_ambiguous.loc[idx]
        n0 = len(sub)

        ser_rows.append({
            "scenario": name,
            "serotype": ser,
            "baseline_n": n0,
            "pass_n": int((~f).sum()),
            "fail_n": int(f.sum()),
            "loss_pct_within_serotype": pct(f.sum(), n0),
            "fail_coverage_n": int(fc.sum()),
            "fail_length_n": int(fl.sum()),
            "fail_ambiguous_fraction_n": int(fa.sum()),
        })

    flags = df.copy()
    flags["scenario"] = name
    flags["fail_coverage"] = fail_cov
    flags["fail_length"] = fail_len
    flags["fail_ambiguous_fraction"] = fail_ambiguous
    flags["fail_any"] = fail_any

    return overall, ser_rows, flags


def make_plots(df: pd.DataFrame, outdir: Path):
    if not HAS_MATPLOTLIB:
        print("Aviso: matplotlib no está disponible; se omiten gráficas.")
        return

    plot_specs = [
        ("QC_COVERAGE", "Genome coverage", "01_hist_genome_coverage.png"),
        ("QC_LENGTH", "FASTA length (nt)", "02_hist_fasta_length.png"),
        ("QC_AMBIGUOUS_FRACTION", "Ambiguous nucleotide fraction (non-ACGT)", "03_hist_ambiguous_fraction.png"),
        ("QC_N_FRACTION", "N fraction (descriptive only)", "04_hist_n_fraction_descriptive.png"),
    ]

    for col, xlabel, filename in plot_specs:
        x = df[col].dropna()
        if x.empty:
            continue
        plt.figure(figsize=(8, 5))
        plt.hist(x, bins=50)
        plt.xlabel(xlabel)
        plt.ylabel("Number of sequences")
        plt.title(f"NCBI DENV - {xlabel}")
        plt.tight_layout()
        plt.savefig(outdir / filename, dpi=180)
        plt.close()


def main():
    args = parse_args()

    input_path = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()

    results_dir = outdir / "results"
    figures_dir = outdir / "figures"
    reports_dir = outdir / "reports"

    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        sys.exit(f"ERROR: No existe el archivo: {input_path}")

    df = pd.read_csv(input_path, sep="\t", dtype=str, low_memory=False)

    # Detectar columnas
    c_accession = find_col(df, ["Accession", "accession", "Accession ID", "seqName"])
    c_serotype = find_col(df, ["serotype", "Serotype", "serotype_curated"])
    c_cov = find_col(df, ["genome_coverage", "coverage", "nextclade__coverage"])
    c_len = find_col(df, ["fasta_length", "Length", "length"])
    c_amb = find_col(df, ["ambiguous_nt_fraction", "ambiguous_fraction", "ambiguousNtFraction"])
    c_n = find_optional_col(df, ["n_fraction", "N_fraction", "nFraction"])

    # Clasificación genómica (opcionales; derivadas de Nextclade u otra curación)
    c_genotype = find_optional_col(df, [
        "genotype", "genotype_nextclade", "Genotype", "clade"
    ])
    c_major = find_optional_col(df, [
        "major_lineage", "majorLineage", "major lineage", "Lineage"
    ])
    c_minor = find_optional_col(df, [
        "minor_lineage", "minorLineage", "minor lineage"
    ])

    # Estandarizar variables QC
    df["ACCESSION_QC"] = df[c_accession].astype(str)
    df["SEROTYPE_QC"] = df[c_serotype].map(normalize_serotype)
    df["QC_COVERAGE"] = to_numeric(df[c_cov])
    df["QC_LENGTH"] = to_numeric(df[c_len])
    df["QC_AMBIGUOUS_FRACTION"] = to_numeric(df[c_amb])
    df["QC_N_FRACTION"] = to_numeric(df[c_n]) if c_n else np.nan

    classification_levels = {}
    if c_genotype:
        df["QC_GENOTYPE"] = df[c_genotype].map(clean_classification)
        classification_levels["genotype"] = "QC_GENOTYPE"
    if c_major:
        df["QC_MAJOR_LINEAGE"] = df[c_major].map(clean_classification)
        classification_levels["major_lineage"] = "QC_MAJOR_LINEAGE"
    if c_minor:
        df["QC_MINOR_LINEAGE"] = df[c_minor].map(clean_classification)
        classification_levels["minor_lineage"] = "QC_MINOR_LINEAGE"

    print("=" * 78)
    print("QC THRESHOLD EXPLORER - NCBI DENGUE")
    print("=" * 78)
    print(f"Archivo: {input_path}")
    print(f"Registros: {len(df):,}")
    print(f"Coverage: {c_cov}")
    print(f"Length:   {c_len}")
    print(f"Ambig. frac. (non-ACGT): {c_amb}")
    print(f"N frac. (descriptive):   {c_n if c_n else 'NO ENCONTRADO'}")
    print(f"Serotype: {c_serotype}")
    print(f"Genotype: {c_genotype if c_genotype else 'NO ENCONTRADO'}")
    print(f"Major lineage: {c_major if c_major else 'NO ENCONTRADO'}")
    print(f"Minor lineage: {c_minor if c_minor else 'NO ENCONTRADO'}")
    print()

    # 1. Línea base por serotipo
    baseline = serotype_baseline(df)
    #baseline.to_csv(outdir / "00_baseline_by_serotype.csv", index=False)

    # 2. Descriptivos
    desc = pd.DataFrame([
        describe_metric(df["QC_COVERAGE"], "genome_coverage"),
        describe_metric(df["QC_LENGTH"], "fasta_length"),
        describe_metric(df["QC_AMBIGUOUS_FRACTION"], "ambiguous_nt_fraction"),
        describe_metric(df["QC_N_FRACTION"], "n_fraction_descriptive"),
    ])
    #desc.to_csv(outdir / "01_descriptive_statistics.csv", index=False)

    # 3. Escaneo de cada umbral por separado
    cov_o, cov_s = threshold_scan(
        df, "QC_COVERAGE", COVERAGE_THRESHOLDS, "min", "genome_coverage"
    )
    len_o, len_s = threshold_scan(
        df, "QC_LENGTH", LENGTH_THRESHOLDS, "min", "fasta_length"
    )
    amb_o, amb_s = threshold_scan(
        df, "QC_AMBIGUOUS_FRACTION", AMBIGUOUS_MAX_THRESHOLDS, "max", "ambiguous_nt_fraction"
    )

    threshold_scan_overall = pd.concat(
        [cov_o, len_o, amb_o],
        ignore_index=True
    )

    threshold_scan_by_serotype = pd.concat(
        [cov_s, len_s, amb_s],
        ignore_index=True
    )

    # 4. Escenarios combinados
    overall_scenarios = []
    serotype_scenarios = []
    all_flags = []
    diversity_summary_rows = []
    diversity_detail_tables = []

    for name, params in COMBINED_SCENARIOS.items():
        overall, ser_rows, flags = evaluate_scenario(df, name, params)
        overall_scenarios.append(overall)
        serotype_scenarios.extend(ser_rows)

        # Conservar solo columnas clave para las secuencias que fallan
        failed = flags.loc[flags["fail_any"], [
            "ACCESSION_QC", "SEROTYPE_QC",
            "QC_COVERAGE", "QC_LENGTH", "QC_AMBIGUOUS_FRACTION", "QC_N_FRACTION",
            "scenario", "fail_coverage", "fail_length",
            "fail_ambiguous_fraction", "fail_any"
        ]].copy()
        all_flags.append(failed)

        # Validación de conservación de diversidad genómica
        pass_mask = ~flags["fail_any"]
        for level_name, class_col in classification_levels.items():
            div_summary, div_detail = classification_diversity(
                df, pass_mask, class_col, level_name, name
            )
            diversity_summary_rows.append(div_summary)
            diversity_detail_tables.append(div_detail)

        scenarios_df = pd.DataFrame(overall_scenarios)
        ser_scenarios_df = pd.DataFrame(serotype_scenarios)

        # Resultado resumido de los escenarios evaluados
        scenarios_output = ser_scenarios_df.merge(
            scenarios_df[
                [
                    "scenario",
                    "coverage_min",
                    "length_min",
                    "ambiguous_fraction_max",
                    "n_total",
                    "n_pass",
                    "pass_pct",
                    "n_fail",
                    "fail_pct",
                ]
            ],
            on="scenario",
            how="left",
        )

        scenarios_output.to_csv(
        results_dir / "NCBI_qc_threshold_scenarios.csv",
        index=False)
        failed_sequences_df = pd.concat(
        all_flags,
        ignore_index=True)

        failed_sequences_df.to_csv(
        results_dir / "NCBI_qc_threshold_failed_sequences.csv",
        index=False)

    # Diversidad de genotipos/linajes antes y después del QC
    diversity_summary_df = pd.DataFrame(diversity_summary_rows)

        # ---------------------------------------------------------------------
    # Guardar detalle de diversidad de genotipos y linajes
    # ---------------------------------------------------------------------

    if diversity_detail_tables:
        diversity_detail_df = pd.concat(
            diversity_detail_tables,
            ignore_index=True,
        )

        diversity_detail_df.to_csv(
            results_dir / "NCBI_qc_threshold_classifications.csv",
            index=False,
        )
    else:
        diversity_detail_df = pd.DataFrame()

    # ---------------------------------------------------------------------
    # Figuras descriptivas
    # ---------------------------------------------------------------------

    make_plots(df, figures_dir)

    # ---------------------------------------------------------------------
    # IMPACTO DE LOS ESCENARIOS SOBRE LAS SECUENCIAS DE MÉXICO
    # ---------------------------------------------------------------------
    # Esta sección NO filtra ni elimina secuencias.
    # Únicamente estima cuántas secuencias mexicanas pasarían o
    # fallarían bajo cada escenario de QC.
    # ---------------------------------------------------------------------

    mexico_mask = (
        df["Country"]
        .fillna("")
        .str.strip()
        .str.lower()
        .isin(["mexico", "méxico"])
    )

    mexico_df = df.loc[mexico_mask].copy()
    mexico_baseline = len(mexico_df)

    mexico_scenario_rows = []

    for name, params in COMBINED_SCENARIOS.items():

        _, _, flags = evaluate_scenario(
            df,
            name,
            params,
        )

        mexico_flags = flags.loc[mexico_mask].copy()

        n_initial = len(mexico_flags)
        n_fail = int(mexico_flags["fail_any"].sum())
        n_pass = n_initial - n_fail

        mexico_scenario_rows.append({
            "scenario": name,
            "serotype": "TOTAL",
            "baseline_n": n_initial,
            "pass_n": n_pass,
            "fail_n": n_fail,
            "retention_pct": pct(n_pass, n_initial),
        })

        for ser in ["DENV1", "DENV2", "DENV3", "DENV4"]:

            ser_mask = mexico_flags["SEROTYPE_QC"].eq(ser)

            ser_initial = int(ser_mask.sum())

            ser_fail = int(
                (
                    ser_mask
                    & mexico_flags["fail_any"]
                ).sum()
            )

            ser_pass = ser_initial - ser_fail

            mexico_scenario_rows.append({
                "scenario": name,
                "serotype": ser,
                "baseline_n": ser_initial,
                "pass_n": ser_pass,
                "fail_n": ser_fail,
                "retention_pct": pct(
                    ser_pass,
                    ser_initial,
                ),
            })

    mexico_scenarios_df = pd.DataFrame(
        mexico_scenario_rows
    )

    # ---------------------------------------------------------------------
    # REPORTE FINAL
    # ---------------------------------------------------------------------

    report = []

    report.append("=" * 78)
    report.append(
        "REPORTE ETAPA 04 - EXPLORACIÓN DE UMBRALES QC NCBI DENGUE"
    )
    report.append("=" * 78)
    report.append("")

    report.append(f"Entrada: {input_path}")
    report.append(
        f"Secuencias evaluadas: {len(df):,}"
    )
    report.append("")

    report.append(
        "IMPORTANTE: esta etapa es exploratoria. "
        "No se eliminó ninguna secuencia."
    )

    # ------------------------------------------------------------------
    # 1. Estado inicial
    # ------------------------------------------------------------------

    report.append("")
    report.append("-" * 78)
    report.append("1. ESTADO INICIAL")
    report.append("-" * 78)
    report.append("")

    report.append(
        baseline.to_string(index=False)
    )

    # ------------------------------------------------------------------
    # 2. Escenarios de QC
    # ------------------------------------------------------------------

    report.append("")
    report.append("-" * 78)
    report.append("2. ESCENARIOS DE QC")
    report.append("-" * 78)
    report.append("")

    report.append(
        scenarios_df[
            [
                "scenario",
                "coverage_min",
                "length_min",
                "ambiguous_fraction_max",
                "n_pass",
                "pass_pct",
                "n_fail",
                "fail_pct",
            ]
        ].to_string(index=False)
    )

    # ------------------------------------------------------------------
    # 3. Impacto por serotipo
    # ------------------------------------------------------------------

    report.append("")
    report.append("-" * 78)
    report.append("3. IMPACTO POR SEROTIPO")
    report.append("-" * 78)
    report.append("")

    report.append(
        ser_scenarios_df[
            [
                "scenario",
                "serotype",
                "baseline_n",
                "pass_n",
                "fail_n",
                "loss_pct_within_serotype",
            ]
        ].to_string(index=False)
    )

    # ------------------------------------------------------------------
    # 4. Conservación de diversidad
    # ------------------------------------------------------------------

    report.append("")
    report.append("-" * 78)
    report.append(
        "4. CONSERVACIÓN DE DIVERSIDAD GENÓMICA"
    )
    report.append("-" * 78)
    report.append("")

    if not diversity_summary_df.empty:

        report.append(
            diversity_summary_df[
                [
                    "scenario",
                    "classification_level",
                    "n_distinct_before",
                    "n_distinct_after",
                    "n_distinct_lost",
                    "diversity_retained_pct",
                    "lost_classifications",
                ]
            ].to_string(index=False)
        )

    else:

        report.append(
            "No se encontraron columnas de clasificación disponibles."
        )

    # ------------------------------------------------------------------
    # 5. México
    # ------------------------------------------------------------------

    report.append("")
    report.append("-" * 78)
    report.append(
        "5. IMPACTO SOBRE SECUENCIAS DE MÉXICO"
    )
    report.append("-" * 78)
    report.append("")

    report.append(
        f"Secuencias iniciales de México: "
        f"{mexico_baseline:,}"
    )
    report.append("")

    report.append(
        mexico_scenarios_df[
            [
                "scenario",
                "serotype",
                "baseline_n",
                "pass_n",
                "fail_n",
                "retention_pct",
            ]
        ].to_string(index=False)
    )

    # ------------------------------------------------------------------
    # 6. Interpretación
    # ------------------------------------------------------------------

    report.append("")
    report.append("-" * 78)
    report.append("6. INTERPRETACIÓN")
    report.append("-" * 78)
    report.append("")

    report.append(
        "Los resultados muestran el impacto potencial de cada "
        "escenario de QC sobre el número de secuencias, los "
        "serotipos, la diversidad genómica y las secuencias "
        "disponibles de México."
    )

    report.append("")

    report.append(
        "Ningún umbral fue aplicado automáticamente en esta etapa."
    )

    report.append(
        "La selección y aplicación definitiva del criterio de QC "
        "corresponde a una etapa posterior."
    )

    # ------------------------------------------------------------------
    # Guardar reporte
    # ------------------------------------------------------------------

    report_path = (
        reports_dir
        / "NCBI_qc_threshold_step4_report.txt"
    )

    report_path.write_text(
        "\n".join(report) + "\n",
        encoding="utf-8",
    )

    # ------------------------------------------------------------------
    # Resumen en terminal
    # ------------------------------------------------------------------

    print()
    print("=" * 78)
    print("ETAPA 04 COMPLETADA")
    print("=" * 78)

    print(
        f"Secuencias evaluadas: {len(df):,}"
    )

    print(
        f"Secuencias de México: {mexico_baseline:,}"
    )

    print()
    print(f"Resultados: {results_dir}")
    print(f"Figuras:    {figures_dir}")
    print(f"Reporte:    {report_path}")

    print()
    print(
        "IMPORTANTE: ninguna secuencia fue eliminada."
    )


if __name__ == "__main__":
    main()
