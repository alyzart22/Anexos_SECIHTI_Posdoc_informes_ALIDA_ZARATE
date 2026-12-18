# QC de ambigüedad: el filtro usa SOLO ambiguous_nt_fraction.
# Esta métrica ya incluye N y cualquier carácter distinto de A/C/G/T.
# n_fraction se conserva únicamente como métrica descriptiva.

#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
QC_THRESHOLD_EXPLORER_GISAID_DENGUE.py

Explorador descriptivo de umbrales QC para GISAID DENV.

Entrada esperada:
  GISAID_metadata_CURATED_FINAL_LINEAGE_FIXED.tsv

Genera:
  - resumen_general.tsv
  - resumen_por_serotipo.tsv
  - escenarios_qc.tsv
  - impacto_clasificacion.tsv
  - conservacion_clasificaciones.tsv
  - clasificaciones_perdidas_completamente.tsv
  - distribucion_ambiguos.tsv
  - QC_Descriptive_GISAID_UNIVERSAL.html

La lógica de clasificación usa las columnas YA CORREGIDAS:
  genotype
  major_lineage
  minor_lineage

El script NO reescribe el dataset. Solo explora el impacto de filtros.

Uso:
python Code/Curacion/QC_THRESHOLD_EXPLORER_GISAID_DENGUE.py \
  --input Data/GISAID/GISAID_CURATION/final/GISAID_metadata_CURATED_FINAL_LINEAGE_FIXED.tsv \
  --outdir Data/GISAID/GISAID_CURATION/final/QC_threshold_GISAID
"""

import argparse
from pathlib import Path
import html
import math
import numpy as np
import pandas as pd


def to_num(s):
    return pd.to_numeric(s, errors="coerce")


def norm_serotype(x):
    s = "" if pd.isna(x) else str(x).strip().upper()
    if s.startswith("DENV"):
        return s
    if s in {"1", "2", "3", "4"}:
        return f"DENV{s}"
    return s if s else "UNASSIGNED"


def pct(n, d):
    return 100.0 * n / d if d else 0.0


def safe_quantile(s, q):
    s = s.dropna()
    return float(s.quantile(q)) if len(s) else np.nan



def classification_conservation_summary(class_df):
    """
    Resume, por escenario y nivel de clasificación:
      - cuántas clasificaciones distintas había antes
      - cuántas quedan después
      - cuántas se pierden completamente
      - % de diversidad retenida
      - cuáles clasificaciones se pierden

    Excluye 'unassigned' del conteo de diversidad porque no representa
    una clasificación biológica asignada.
    """
    if class_df.empty:
        return pd.DataFrame()

    rows = []
    scenarios = class_df["scenario"].drop_duplicates().tolist()
    levels = ["genotype", "major_lineage", "minor_lineage"]

    for scenario in scenarios:
        for level in levels:
            q = class_df[
                (class_df["scenario"] == scenario)
                & (class_df["classification_level"] == level)
                & (class_df["classification"] != "unassigned")
            ].copy()

            if q.empty:
                continue

            n_before = int((q["n_before"] > 0).sum())
            n_after = int((q["n_after"] > 0).sum())
            n_lost = n_before - n_after

            lost = q[q["n_after"] == 0].copy()

            # Nombre + serotipo + abundancia original para facilitar decisión biológica.
            if len(lost):
                lost_items = [
                    f"{r.SEROTYPE_QC}:{r.classification}(n={int(r.n_before)})"
                    for r in lost.sort_values(
                        ["SEROTYPE_QC", "classification"]
                    ).itertuples(index=False)
                ]
                lost_names = "; ".join(lost_items)
            else:
                lost_names = "NONE"

            rows.append({
                "scenario": scenario,
                "classification_level": level,
                "n_distinct_before": n_before,
                "n_distinct_after": n_after,
                "n_distinct_lost": n_lost,
                "diversity_retained_pct": pct(n_after, n_before),
                "lost_classifications": lost_names,
            })

    return pd.DataFrame(rows)


def print_conservation_summary(conservation_df):
    print()
    print("Conservación de genotipos/linajes:")
    if conservation_df.empty:
        print("  Sin datos de clasificación.")
    else:
        print(conservation_df.to_string(index=False))
    print()


def lost_classifications_detail(class_df):
    """
    Tabla detallada SOLO de clasificaciones perdidas completamente.
    Excluye 'unassigned'.
    """
    if class_df.empty:
        return pd.DataFrame()

    lost = class_df[
        (class_df["lost_completely"])
        & (class_df["classification"] != "unassigned")
    ].copy()

    cols = [
        "scenario", "classification_level", "SEROTYPE_QC",
        "classification", "n_before", "n_after", "n_removed",
        "removed_pct_within_classification"
    ]
    if lost.empty:
        return pd.DataFrame(columns=cols)

    return (
        lost[cols]
        .sort_values(
            ["scenario", "classification_level", "SEROTYPE_QC", "classification"]
        )
        .reset_index(drop=True)
    )


def classification_impact(df, keep_mask, scenario):
    rows = []
    for level in ["genotype", "major_lineage", "minor_lineage"]:
        if level not in df.columns:
            continue

        tmp = df[["SEROTYPE_QC", level]].copy()
        tmp[level] = tmp[level].fillna("").astype(str).str.strip()
        tmp.loc[tmp[level] == "", level] = "unassigned"

        before = (
            tmp.groupby(["SEROTYPE_QC", level], dropna=False)
            .size()
            .rename("n_before")
            .reset_index()
            .rename(columns={level: "classification"})
        )

        aft = tmp.loc[keep_mask]
        after = (
            aft.groupby(["SEROTYPE_QC", level], dropna=False)
            .size()
            .rename("n_after")
            .reset_index()
            .rename(columns={level: "classification"})
        )

        z = before.merge(
            after, on=["SEROTYPE_QC", "classification"], how="left"
        )
        z["n_after"] = z["n_after"].fillna(0).astype(int)
        z["n_removed"] = z["n_before"] - z["n_after"]
        z["removed_pct_within_classification"] = np.where(
            z["n_before"] > 0,
            100 * z["n_removed"] / z["n_before"],
            0.0
        )
        z["lost_completely"] = z["n_after"].eq(0)
        z["scenario"] = scenario
        z["classification_level"] = level
        rows.append(z)

    if not rows:
        return pd.DataFrame()
    return pd.concat(rows, ignore_index=True)




def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--outdir", required=True)

    # Umbrales reproducibles. La ambigüedad se evalúa SOLO con ambiguous_nt_fraction,
    # que ya incluye N y cualquier carácter distinto de A/C/G/T.
    ap.add_argument("--min-coverage-lenient", type=float, default=0.90)
    ap.add_argument("--max-ambiguous-fraction-lenient", type=float, default=0.05)
    ap.add_argument("--min-length-lenient", type=int, default=9500)

    ap.add_argument("--min-coverage-moderate", type=float, default=0.95)
    ap.add_argument("--max-ambiguous-fraction-moderate", type=float, default=0.05)
    ap.add_argument("--min-length-moderate", type=int, default=10000)

    ap.add_argument("--min-coverage-strict", type=float, default=0.98)
    ap.add_argument("--max-ambiguous-fraction-strict", type=float, default=0.01)
    ap.add_argument("--min-length-strict", type=int, default=10500)

    args = ap.parse_args()

    input_path = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()

    results_dir = outdir / "results"
    figures_dir = outdir / "figures"
    reports_dir = outdir / "reports"

    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(
    input_path,
    sep="\t",
    dtype=str,
    keep_default_na=False,
    low_memory=False)

    # Serotipo preferente: columna normalizada "serotype"; fallback a Serotype.
    if "serotype" in df.columns:
        ser = df["serotype"]
    elif "Serotype" in df.columns:
        ser = df["Serotype"]
    else:
        raise ValueError("No encuentro 'serotype' ni 'Serotype'.")

    df["SEROTYPE_QC"] = ser.map(norm_serotype)

    required_num = {
        "fasta_length": np.nan,
        "n_count": 0,
        "ambiguous_nt_count": 0,
        "n_fraction": 0,
        "ambiguous_nt_fraction": 0,
        "genome_coverage": np.nan,
        "non_iupac_nt_count": 0,
    }

    for c, default in required_num.items():
        if c not in df.columns:
            df[c] = default
        df[c] = to_num(df[c])

    # Si genome_coverage falta pero tenemos alignmentStart/alignmentEnd/fasta_length,
    # intentar una aproximación solo para exploración.
    if df["genome_coverage"].isna().all():
        if "alignmentStart" in df.columns and "alignmentEnd" in df.columns:
            st = to_num(df["alignmentStart"])
            en = to_num(df["alignmentEnd"])
            denom = df["fasta_length"].replace(0, np.nan)
            approx = (en - st + 1) / denom
            df["genome_coverage"] = approx.clip(lower=0, upper=1)

    # Resumen general
        # ---------------------------------------------------------------------
    # Escenarios de QC
    # ---------------------------------------------------------------------
    # Esta etapa es exclusivamente exploratoria.
    # Los escenarios se evalúan, pero ninguna secuencia se elimina.
    # ---------------------------------------------------------------------

    scenarios = {
        "A_Laxo": {
            "coverage_min": args.min_coverage_lenient,
            "length_min": args.min_length_lenient,
            "ambiguous_fraction_max": args.max_ambiguous_fraction_lenient,
        },
        "B_Propuesto": {
            "coverage_min": args.min_coverage_moderate,
            "length_min": args.min_length_moderate,
            "ambiguous_fraction_max": args.max_ambiguous_fraction_moderate,
        },
        "C_Estricto": {
            "coverage_min": args.min_coverage_strict,
            "length_min": args.min_length_strict,
            "ambiguous_fraction_max": args.max_ambiguous_fraction_strict,
        },
    }

    overall_scenarios = []
    serotype_scenarios = []
    all_flags = []
    diversity_detail_tables = []

    for scenario_name, params in scenarios.items():

        fail_coverage = (
            df["genome_coverage"].isna()
            | (df["genome_coverage"] < params["coverage_min"])
        )

        fail_length = (
            df["fasta_length"].isna()
            | (df["fasta_length"] < params["length_min"])
        )

        fail_ambiguous = (
            df["ambiguous_nt_fraction"].isna()
            | (
                df["ambiguous_nt_fraction"]
                > params["ambiguous_fraction_max"]
            )
        )

        fail_any = (
            fail_coverage
            | fail_length
            | fail_ambiguous
        )

        keep_mask = ~fail_any

        n_total = len(df)
        n_pass = int(keep_mask.sum())
        n_fail = int(fail_any.sum())

        overall_scenarios.append({
            "scenario": scenario_name,
            "coverage_min": params["coverage_min"],
            "length_min": params["length_min"],
            "ambiguous_fraction_max": params["ambiguous_fraction_max"],
            "n_total": n_total,
            "n_pass": n_pass,
            "pass_pct": pct(n_pass, n_total),
            "n_fail": n_fail,
            "fail_pct": pct(n_fail, n_total),
        })

        # -------------------------------------------------------------
        # Impacto por serotipo
        # -------------------------------------------------------------

        for serotype in ["DENV1", "DENV2", "DENV3", "DENV4"]:

            ser_mask = df["SEROTYPE_QC"].eq(serotype)

            baseline_n = int(ser_mask.sum())

            pass_n = int(
                (ser_mask & keep_mask).sum()
            )

            fail_n = baseline_n - pass_n

            serotype_scenarios.append({
                "scenario": scenario_name,
                "serotype": serotype,
                "baseline_n": baseline_n,
                "pass_n": pass_n,
                "fail_n": fail_n,
                "loss_pct_within_serotype": pct(
                    fail_n,
                    baseline_n,
                ),
            })

        # -------------------------------------------------------------
        # Secuencias que fallarían
        # -------------------------------------------------------------

        flag_cols = [
            "accession",
            "SEROTYPE_QC",
            "genome_coverage",
            "fasta_length",
            "ambiguous_nt_fraction",
        ]

        available_flag_cols = [
            c for c in flag_cols
            if c in df.columns
        ]

        flags = df[available_flag_cols].copy()

        flags["scenario"] = scenario_name
        flags["fail_coverage"] = fail_coverage
        flags["fail_length"] = fail_length
        flags["fail_ambiguous"] = fail_ambiguous
        flags["fail_any"] = fail_any

        flags = flags.loc[
            flags["fail_any"]
        ].copy()

        all_flags.append(flags)

        # -------------------------------------------------------------
        # Conservación de genotipos y linajes
        # -------------------------------------------------------------

        class_impact = classification_impact(
            df,
            keep_mask,
            scenario_name,
        )

        if not class_impact.empty:
            diversity_detail_tables.append(
                class_impact
            )

    # ---------------------------------------------------------------------
    # Tablas generales
    # ---------------------------------------------------------------------

    scenarios_df = pd.DataFrame(
        overall_scenarios
    )

    ser_scenarios_df = pd.DataFrame(
        serotype_scenarios
    )

    # ---------------------------------------------------------------------
    # Guardar escenarios
    # ---------------------------------------------------------------------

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
        results_dir
        / "GISAID_qc_threshold_scenarios.csv",
        index=False,
    )

    # ---------------------------------------------------------------------
    # Guardar secuencias que fallarían algún escenario
    # ---------------------------------------------------------------------

    if all_flags:

        failed_sequences_df = pd.concat(
            all_flags,
            ignore_index=True,
        )

    else:

        failed_sequences_df = pd.DataFrame()

    failed_sequences_df.to_csv(
        results_dir
        / "GISAID_qc_threshold_failed_sequences.csv",
        index=False,
    )

    # ---------------------------------------------------------------------
    # Diversidad de genotipos y linajes
    # ---------------------------------------------------------------------

    if diversity_detail_tables:

        diversity_detail_df = pd.concat(
            diversity_detail_tables,
            ignore_index=True,
        )

        diversity_detail_df.to_csv(
            results_dir
            / "GISAID_qc_threshold_classifications.csv",
            index=False,
        )

        diversity_summary_df = (
            classification_conservation_summary(
                diversity_detail_df
            )
        )

    else:

        diversity_detail_df = pd.DataFrame()
        diversity_summary_df = pd.DataFrame()

    # ---------------------------------------------------------------------
    # Figuras descriptivas
    # ---------------------------------------------------------------------

    import matplotlib.pyplot as plt

    plot_specs = [
        (
            "genome_coverage",
            "Cobertura genómica",
            "01_hist_genome_coverage.png",
        ),
        (
            "fasta_length",
            "Longitud de secuencia (nt)",
            "02_hist_fasta_length.png",
        ),
        (
            "ambiguous_nt_fraction",
            "Fracción de nucleótidos ambiguos",
            "03_hist_ambiguous_fraction.png",
        ),
    ]

    for column, xlabel, filename in plot_specs:

        values = df[column].dropna()

        if values.empty:
            continue

        plt.figure(figsize=(8, 5))

        plt.hist(
            values,
            bins=50,
        )

        plt.xlabel(xlabel)
        plt.ylabel("Número de secuencias")
        plt.title(
            f"GISAID DENV - {xlabel}"
        )

        plt.tight_layout()

        plt.savefig(
            figures_dir / filename,
            dpi=300,
            bbox_inches="tight",
        )

        plt.close()

    # ---------------------------------------------------------------------
    # Impacto sobre secuencias de México
    # ---------------------------------------------------------------------
    # GISAID utiliza la columna normalizada "country".
    # Esta sección simula cada escenario; no elimina secuencias.
    # ---------------------------------------------------------------------

    if "country" not in df.columns:
        raise ValueError(
            "No se encontró la columna normalizada 'country'."
        )

    mexico_mask = (
        df["country"]
        .fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["mexico", "méxico"])
    )

    mexico_baseline = int(
        mexico_mask.sum()
    )

    mexico_scenario_rows = []

    for scenario_name, params in scenarios.items():

        fail_coverage = (
            df["genome_coverage"].isna()
            | (df["genome_coverage"] < params["coverage_min"])
        )

        fail_length = (
            df["fasta_length"].isna()
            | (df["fasta_length"] < params["length_min"])
        )

        fail_ambiguous = (
            df["ambiguous_nt_fraction"].isna()
            | (
                df["ambiguous_nt_fraction"]
                > params["ambiguous_fraction_max"]
            )
        )

        fail_any = (
            fail_coverage
            | fail_length
            | fail_ambiguous
        )

        keep_mask = ~fail_any

        # Total México
        initial_n = int(
            mexico_mask.sum()
        )

        pass_n = int(
            (mexico_mask & keep_mask).sum()
        )

        fail_n = initial_n - pass_n

        mexico_scenario_rows.append({
            "scenario": scenario_name,
            "serotype": "TOTAL",
            "baseline_n": initial_n,
            "pass_n": pass_n,
            "fail_n": fail_n,
            "retention_pct": pct(
                pass_n,
                initial_n,
            ),
        })

        # México por serotipo
        for serotype in [
            "DENV1",
            "DENV2",
            "DENV3",
            "DENV4",
        ]:

            ser_mask = (
                mexico_mask
                & df["SEROTYPE_QC"].eq(serotype)
            )

            ser_initial = int(
                ser_mask.sum()
            )

            ser_pass = int(
                (ser_mask & keep_mask).sum()
            )

            ser_fail = (
                ser_initial - ser_pass
            )

            mexico_scenario_rows.append({
                "scenario": scenario_name,
                "serotype": serotype,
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
    # Estado inicial por serotipo
    # ---------------------------------------------------------------------

    baseline_rows = []

    for serotype in [
        "DENV1",
        "DENV2",
        "DENV3",
        "DENV4",
    ]:

        baseline_rows.append({
            "serotype": serotype,
            "n": int(
                df["SEROTYPE_QC"]
                .eq(serotype)
                .sum()
            ),
        })

    baseline = pd.DataFrame(
        baseline_rows
    )

    # ---------------------------------------------------------------------
    # REPORTE FINAL
    # ---------------------------------------------------------------------

    report = []

    report.append("=" * 78)
    report.append(
        "REPORTE ETAPA 04 - EXPLORACIÓN DE UMBRALES QC GISAID DENGUE"
    )
    report.append("=" * 78)
    report.append("")

    report.append(
        f"Entrada: {input_path}"
    )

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
        baseline.to_string(
            index=False
        )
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
        ].to_string(
            index=False
        )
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
        ].to_string(
            index=False
        )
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
            ].to_string(
                index=False
            )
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
        ].to_string(
            index=False
        )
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
        / "GISAID_qc_threshold_step4_report.txt"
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
    print("ETAPA 04 COMPLETADA - GISAID")
    print("=" * 78)

    print(
        f"Secuencias evaluadas: {len(df):,}"
    )

    print(
        f"Secuencias de México: {mexico_baseline:,}"
    )

    print()
    print(
        f"Resultados: {results_dir}"
    )
    print(
        f"Figuras:    {figures_dir}"
    )
    print(
        f"Reporte:    {report_path}"
    )

    print()
    print(
        "IMPORTANTE: ninguna secuencia fue eliminada."
    )

if __name__ == "__main__":
    main()
