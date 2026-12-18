from pathlib import Path
from datetime import datetime
import argparse

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.ticker import MultipleLocator, StrMethodFormatter
from matplotlib.colors import LinearSegmentedColormap


# ============================================================
# FIGURA - CASOS CONFIRMADOS Y SEROTIPOS DE DENGUE
# VERSION 6 - HEATMAP COMPACTO Y MAYOR CONTRASTE
# Code: Alida Zárate - Dec 2026
# ============================================================
#
# Panel a:
# Casos confirmados anuales y distribución de serotipos.
# Barras apiladas.
# Un único eje Y.
# Leyenda horizontal dentro de la gráfica.
# Etiquetas numéricas próximas a las barras.
# Título del eje X: Year.
#
# Panel b:
# Distribución geográfica mensual de DENV3 durante 2023.
# Proporciones respecto al total nacional mensual.
# Solo se grafican estados que alcanzaron >=10% en algún mes.
# Celdas cuadradas.
# Paleta azul personalizada de mayor contraste.
#
# El filtro se aplica exclusivamente a la visualización.
# Los CSV conservan todos los estados originales.
#
# Ejecutar:
# python Fig_articulu_Denv3_v6.py
# environment env_dengue.yml
# ============================================================


# ============================================================
# 1. CONFIGURACIÓN GENERAL
# ============================================================

BASE_DIR = Path(__file__).resolve().parent

EXCEL_FILE = BASE_DIR / "CasosConfirmadosTipificados.xlsx"

SHEET_NAME = "Hoja1"

SHEET_NAME_B = "panel_b"

DPI = 600

FIGSIZE = (7.0, 3.5)

INCLUDE_PANEL_B = True

# Dimensiones de la figura completa

'''FIGSIZE_TWO_PANELS = (7.0, 5.8)
# Altura relativa de los paneles
PANEL_HEIGHT_RATIOS = [1.4, 1.0]
# Separación vertical entre paneles
PANEL_HSPACE = 0.32'''

# Dimensiones de la figura en centímetros

FIG_WIDTH_CM = 15.0

FIG_HEIGHT_CM = 10.0

# Conversión de centímetros a pulgadas

FIGSIZE_TWO_PANELS = (
    FIG_WIDTH_CM / 2.54,
    FIG_HEIGHT_CM / 2.54
)

# Altura relativa de los paneles

PANEL_HEIGHT_RATIOS = [1.3, 1.0]

# Separación vertical entre paneles

PANEL_HSPACE = 0.40


SEROTYPES = [
    "DENV1",
    "DENV2",
    "DENV3",
    "DENV4"
]

COLORS = {
    "DENV1": "#440154",
    "DENV2": "#31688E",
    "DENV3": "#35B779",
    "DENV4": "#FDE725",
    "Not serotyped": "#D9D9D9"
}

BAR_WIDTH = 0.85

EXPORT_PDF = False

EXPORT_ANNUAL_CSV = False


# ============================================================
# 1A. CONFIGURACIÓN DEL PANEL A
# ============================================================

# Eje Y principal - casos confirmados

CONFIRMED_YMAX = 140000

CONFIRMED_YSTEP = 20000

# Separación de etiquetas sobre las barras

CONFIRMED_LABEL_OFFSET = 0.004

CONFIRMED_LABEL_FONTSIZE = 7

# Título del eje X

PANEL_A_XLABEL = "Year"

PANEL_A_XLABEL_PAD = 4

# Configuración de leyenda horizontal

LEGEND_NCOL = 5

LEGEND_X = 0.02

LEGEND_Y = 0.98

LEGEND_FONTSIZE = 7

LEGEND_COLUMN_SPACING = 0.9

LEGEND_HANDLE_LENGTH = 1.5

LEGEND_HANDLE_TEXT_PAD = 0.4


# ============================================================
# 1B. CONFIGURACIÓN DEL HEATMAP
# ============================================================

HEATMAP_YEAR = 2023

HEATMAP_SEROTYPE = "DENV3"

# Paleta predeterminada si se desactiva la personalizada

HEATMAP_CMAP = "Blues"

# Activar paleta personalizada de mayor contraste

HEATMAP_CUSTOM_CMAP = True

# Escala de colores personalizada.
# Las posiciones representan proporciones entre 0 y 1.
#
# 0.00 = 0%
# 0.10 = 10%
# 0.25 = 25%
# 0.50 = 50%
# 0.75 = 75%
# 1.00 = 100%

HEATMAP_COLOR_POINTS = [

    (0.00, "#FFFFFF"),

    (0.10, "#BDD7E7"),

    (0.25, "#6BAED6"),

    (0.50, "#3182BD"),

    (0.75, "#08519C"),

    (1.00, "#08306B")

]

HEATMAP_MISSING_COLOR = "#D9D9D9"

HEATMAP_LINEWIDTH = 0.35

# Tamaño de letra de los estados
# Anteriormente: 6

HEATMAP_STATE_FONTSIZE = 8

HEATMAP_MONTH_FONTSIZE = 6.5

HEATMAP_N_FONTSIZE = 5.5

# Título del eje Y

HEATMAP_YLABEL = "State"

HEATMAP_YLABEL_FONTSIZE = 8

# Posición horizontal del título State.
# Valores más negativos lo desplazan hacia la izquierda.

HEATMAP_YLABEL_X = -0.19

HEATMAP_YLABEL_Y = 0.50

# Forma de las celdas
#
# "equal" = celdas cuadradas
# "auto"  = celdas adaptadas al espacio disponible

#HEATMAP_ASPECT = "equal"
HEATMAP_ASPECT = "auto"

# Configuración de la barra de color

HEATMAP_COLORBAR_X = 1.035

HEATMAP_COLORBAR_Y = 0.10

HEATMAP_COLORBAR_WIDTH = 0.035

HEATMAP_COLORBAR_HEIGHT = 0.80

HEATMAP_COLORBAR_FONTSIZE = 7

HEATMAP_COLORBAR_LABEL_PAD = 12

MONTHS = [
    f"{month:02d}"
    for month in range(1, 13)
]


# ============================================================
# 1C. CONFIGURACIÓN DE PROPORCIONES MENSUALES
# ============================================================

# True  = proporciones mensuales (%)
# False = número absoluto de casos DENV3

HEATMAP_USE_PERCENTAGES = True

HEATMAP_SHOW_MONTHLY_N = True

HEATMAP_PERCENTAGE_MIN = 0

HEATMAP_PERCENTAGE_MAX = 100

HEATMAP_PERCENTAGE_STEP = 20


# ============================================================
# 1D. FILTRADO DE ESTADOS DEL HEATMAP
# ============================================================

# True  = aplicar filtro de estados
# False = mostrar todos los estados

HEATMAP_FILTER_STATES = True

# Porcentaje mínimo que debe alcanzar un estado
# en al menos uno de los 12 meses.
#
# Si todos los meses son menores al umbral,
# el estado no se grafica.
#
# Si alcanza o supera el umbral en algún mes,
# se grafican sus 12 meses completos.

HEATMAP_MIN_PERCENTAGE = 10.0


# ============================================================
# 2. CONFIGURACIÓN ESTÉTICA
# ============================================================

plt.rcParams.update({

    "font.family": "Arial",
    "font.size": 8,

    "axes.labelsize": 8,
    "axes.titlesize": 9,
    "axes.linewidth": 0.7,

    "xtick.labelsize": 7,
    "ytick.labelsize": 7,

    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,

    "xtick.major.size": 3,
    "ytick.major.size": 3,

    "legend.fontsize": 7,
    "legend.title_fontsize": 8,

    "pdf.fonttype": 42,
    "ps.fonttype": 42,

    "savefig.facecolor": "white",
    "figure.facecolor": "white"

})


# ============================================================
# 3. LECTURA Y PROCESAMIENTO DE DATOS NACIONALES
# ============================================================

def load_data(excel, sheet_name):

    df = pd.read_excel(
        excel,
        sheet_name=sheet_name
    )

    df.columns = df.columns.astype(str).str.strip()

    required = [
        "Etiquetas de fila",
        "DENV1",
        "DENV2",
        "DENV3",
        "DENV4",
        "Tipificado",
        "Confirm (C)"
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:

        raise ValueError(
            f"Faltan las siguientes columnas: {missing}\n"
            f"Columnas disponibles: {df.columns.tolist()}"
        )

    # ========================================================
    # EXTRAER AÑO
    # ========================================================

    df["Year"] = (
        df["Etiquetas de fila"]
        .astype(str)
        .str.strip()
        .str.extract(r"^(\d{4})", expand=False)
    )

    df = df.dropna(subset=["Year"]).copy()

    df["Year"] = df["Year"].astype(int)

    if df.empty:

        raise ValueError(
            "No se encontraron años válidos en el Excel."
        )

    # ========================================================
    # CONVERTIR COLUMNAS A VALORES NUMÉRICOS
    # ========================================================

    numeric_cols = SEROTYPES + [
        "Tipificado",
        "Confirm (C)"
    ]

    for col in numeric_cols:

        original = df[col]

        converted = pd.to_numeric(
            original,
            errors="coerce"
        )

        invalid = original.notna() & converted.isna()

        if invalid.any():

            raise ValueError(
                f"Valores no numéricos en la columna {col}."
            )

        if col in SEROTYPES:

            df[col] = converted.fillna(0)

        else:

            if converted.isna().any():

                raise ValueError(
                    f"Existen valores vacíos en {col}."
                )

            df[col] = converted

        if (df[col] < 0).any():

            raise ValueError(
                f"Existen valores negativos en {col}."
            )

    # ========================================================
    # AGRUPACIÓN ANUAL
    # ========================================================

    annual = (
        df.groupby("Year")[numeric_cols]
        .sum()
        .sort_index()
    )

    annual = annual.rename(columns={
        "Confirm (C)": "Confirmed",
        "Tipificado": "Serotyped"
    })

    annual["Total_DENV"] = (
        annual[SEROTYPES].sum(axis=1)
    )

    # ========================================================
    # VALIDACIÓN DE LOS DATOS
    # ========================================================

    invalid_serotypes = (
        annual["Total_DENV"] != annual["Serotyped"]
    )

    if invalid_serotypes.any():

        print(
            "\nERROR: Los serotipos no coinciden con Tipificado."
        )

        print(
            annual.loc[
                invalid_serotypes,
                ["Total_DENV", "Serotyped"]
            ]
        )

        raise ValueError(
            "Revisar los totales anuales antes de graficar."
        )

    if (annual["Serotyped"] > annual["Confirmed"]).any():

        raise ValueError(
            "Existen años con más casos tipificados "
            "que casos confirmados."
        )

    if (annual["Confirmed"] <= 0).any():

        raise ValueError(
            "Existen años sin casos confirmados."
        )

    annual["Not serotyped"] = (
        annual["Confirmed"] - annual["Serotyped"]
    )

    # ========================================================
    # FRECUENCIAS RELATIVAS
    # ========================================================

    categories = SEROTYPES + ["Not serotyped"]

    for category in categories:

        annual[f"{category}_freq"] = (
            annual[category] / annual["Confirmed"]
        )

    annual["Serotyped_freq"] = (
        annual["Serotyped"] / annual["Confirmed"]
    )

    frequency_cols = [
        f"{category}_freq"
        for category in categories
    ]

    annual["Total_frequency"] = (
        annual[frequency_cols].sum(axis=1)
    )

    if not np.allclose(
        annual["Total_frequency"],
        1.0
    ):

        raise ValueError(
            "Las frecuencias relativas no suman 1.0."
        )

    return annual


# ============================================================
# 3B. LECTURA DE DATOS MENSUALES ESTATALES
# ============================================================

def load_state_data(excel, sheet_name):

    df = pd.read_excel(
        excel,
        sheet_name=sheet_name
    )

    # ========================================================
    # NORMALIZAR ENCABEZADOS
    # ========================================================

    normalized_columns = []

    for col in df.columns:

        col = str(col).strip()

        try:

            number = float(col)

            if number.is_integer() and 1 <= number <= 12:

                col = f"{int(number):02d}"

        except ValueError:

            pass

        normalized_columns.append(col)

    df.columns = normalized_columns

    if df.columns.duplicated().any():

        raise ValueError(
            "Existen encabezados duplicados en panel_b."
        )

    # ========================================================
    # VALIDAR COLUMNAS REQUERIDAS
    # ========================================================

    required = [
        "Estado",
        "RESULTADO_PCR"
    ] + MONTHS

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:

        raise ValueError(
            f"Faltan columnas en {sheet_name}: {missing}\n"
            f"Columnas disponibles: {df.columns.tolist()}"
        )

    # ========================================================
    # LIMPIAR NOMBRES DE ESTADOS
    # ========================================================

    df["Estado"] = (
        df["Estado"]
        .astype("string")
        .str.strip()
        .str.upper()
        .str.replace(r"\s+", " ", regex=True)
    )

    df["RESULTADO_PCR"] = (
        df["RESULTADO_PCR"]
        .astype("string")
        .str.strip()
        .str.upper()
    )

    df = df[
        df["Estado"].notna()
        & df["Estado"].ne("")
        & ~df["Estado"].isin([
            "TOTAL",
            "TOTAL GENERAL",
            "GRAND TOTAL"
        ])
    ].copy()

    # ========================================================
    # CONSERVAR TODOS LOS ESTADOS DISPONIBLES
    # ========================================================

    all_states = sorted(
        df["Estado"].unique()
    )

    # ========================================================
    # FILTRAR EXCLUSIVAMENTE DENV3
    # ========================================================

    df = df[
        df["RESULTADO_PCR"] == HEATMAP_SEROTYPE
    ].copy()

    if df.empty:

        raise ValueError(
            f"No se encontraron registros de "
            f"{HEATMAP_SEROTYPE} en {sheet_name}."
        )

    # ========================================================
    # CONVERTIR LOS MESES A VALORES NUMÉRICOS
    # ========================================================

    for month in MONTHS:

        original = df[month]

        converted = pd.to_numeric(
            original,
            errors="coerce"
        )

        invalid = original.notna() & converted.isna()

        if invalid.any():

            raise ValueError(
                f"Valores no numéricos en el mes {month}."
            )

        # Las celdas vacías se interpretan como cero
        # dentro de las filas DENV3 existentes.

        df[month] = converted.fillna(0)

        if (df[month] < 0).any():

            raise ValueError(
                f"Existen casos negativos en el mes {month}."
            )

        if (df[month] % 1 != 0).any():

            raise ValueError(
                f"Existen casos no enteros en el mes {month}."
            )

        df[month] = df[month].astype(int)

    # ========================================================
    # VALIDAR UNA FILA DENV3 POR ESTADO
    # ========================================================

    duplicated = df.duplicated(
        subset=["Estado"],
        keep=False
    )

    if duplicated.any():

        print(
            df.loc[
                duplicated,
                ["Estado", "RESULTADO_PCR"]
            ]
        )

        raise ValueError(
            "Existen múltiples filas DENV3 para un mismo estado."
        )

    # ========================================================
    # VALIDAR TOTALES MENSUALES
    # ========================================================

    if "Total" in df.columns:

        reported_total = pd.to_numeric(
            df["Total"],
            errors="raise"
        )

        calculated_total = df[MONTHS].sum(axis=1)

        invalid_total = (
            reported_total.notna()
            & calculated_total.ne(reported_total)
        )

        if invalid_total.any():

            print(
                "\nERROR: Los totales mensuales no coinciden."
            )

            print(
                pd.DataFrame({
                    "Estado": df["Estado"],
                    "Reported": reported_total,
                    "Calculated": calculated_total
                }).loc[invalid_total]
            )

            raise ValueError(
                "Revisar los totales mensuales de DENV3."
            )

    # ========================================================
    # CONSTRUIR MATRIZ DE CASOS ABSOLUTOS
    # ========================================================

    heatmap_data = (
        df.set_index("Estado")[MONTHS]
        .copy()
    )

    heatmap_data = heatmap_data.reindex(
        index=all_states
    )

    heatmap_data = heatmap_data.sort_index(
        ascending=True
    )

    heatmap_data = heatmap_data.reindex(
        columns=MONTHS
    )

    heatmap_data.index.name = "State"

    return heatmap_data


# ============================================================
# 3C. CALCULAR PROPORCIONES MENSUALES
# ============================================================

def calculate_monthly_proportions(heatmap_data):

    monthly_totals = heatmap_data.sum(
        axis=0,
        min_count=1
    )

    denominators = monthly_totals.replace(
        0,
        np.nan
    )

    # ========================================================
    # NORMALIZACIÓN POR COLUMNA
    # ========================================================

    proportions = (
        heatmap_data
        .div(
            denominators,
            axis=1
        )
        * 100
    )

    # ========================================================
    # VALIDAR QUE CADA MES SUME 100%
    # ========================================================

    percentage_totals = proportions.sum(
        axis=0,
        min_count=1
    )

    valid_months = monthly_totals.gt(0)

    if not np.allclose(
        percentage_totals.loc[valid_months],
        100.0
    ):

        raise ValueError(
            "Las proporciones mensuales no suman 100%."
        )

    valid_values = proportions.to_numpy(dtype=float)

    valid_values = valid_values[
        np.isfinite(valid_values)
    ]

    if (
        (valid_values < 0).any()
        or (valid_values > 100.000001).any()
    ):

        raise ValueError(
            "Existen proporciones fuera del intervalo 0-100%."
        )

    # ========================================================
    # IDENTIFICAR MESES SIN CASOS
    # ========================================================

    zero_months = monthly_totals.index[
        monthly_totals.eq(0)
    ]

    if len(zero_months) > 0:

        print(
            "\nADVERTENCIA: Meses sin casos DENV3:"
        )

        for month in zero_months:

            print(f"  - {month}")

        print(
            "Estos meses se mostrarán en gris "
            "porque no es posible calcular proporciones."
        )

    return proportions, monthly_totals


# ============================================================
# 3D. FILTRAR ESTADOS PARA LA VISUALIZACIÓN
# ============================================================

def filter_heatmap_states(
    heatmap_data,
    proportions
):

    if not HEATMAP_FILTER_STATES:

        return (
            heatmap_data.copy(),
            proportions.copy()
        )

    # ========================================================
    # VALIDAR UMBRAL
    # ========================================================

    if not 0 <= HEATMAP_MIN_PERCENTAGE <= 100:

        raise ValueError(
            "HEATMAP_MIN_PERCENTAGE debe estar "
            "entre 0 y 100."
        )

    # ========================================================
    # IDENTIFICAR ESTADOS QUE ALCANZAN EL UMBRAL
    # ========================================================

    keep_states = (
        proportions >= HEATMAP_MIN_PERCENTAGE
    ).any(axis=1)

    included_states = proportions.index[
        keep_states
    ]

    excluded_states = proportions.index[
        ~keep_states
    ]

    # ========================================================
    # CALCULAR ESTADÍSTICAS DEL FILTRADO
    # ========================================================

    max_percentages = proportions.max(
        axis=1
    )

    months_above_threshold = (
        proportions >= HEATMAP_MIN_PERCENTAGE
    ).sum(axis=1)

    filter_summary = pd.DataFrame({

        "Max_monthly_percentage": max_percentages,

        "Months_at_or_above_threshold": months_above_threshold,

        "Included": keep_states

    })

    # ========================================================
    # MOSTRAR RESUMEN EN TERMINAL
    # ========================================================

    print("\n" + "=" * 75)

    print("HEATMAP - STATE FILTERING")

    print("=" * 75)

    print(
        f"Minimum monthly percentage: "
        f"{HEATMAP_MIN_PERCENTAGE}%"
    )

    print(
        f"Total states: {len(proportions)}"
    )

    print(
        f"Included states: {len(included_states)}"
    )

    print(
        f"Excluded states: {len(excluded_states)}"
    )

    # ========================================================
    # ESTADOS INCLUIDOS
    # ========================================================

    print("\nINCLUDED STATES:")

    if len(included_states) > 0:

        print(
            filter_summary.loc[
                included_states,
                [
                    "Max_monthly_percentage",
                    "Months_at_or_above_threshold"
                ]
            ].round(2).to_string()
        )

    else:

        print("None")

    # ========================================================
    # ESTADOS EXCLUIDOS
    # ========================================================

    print("\nEXCLUDED STATES:")

    if len(excluded_states) > 0:

        print(
            filter_summary.loc[
                excluded_states,
                [
                    "Max_monthly_percentage",
                    "Months_at_or_above_threshold"
                ]
            ].round(2).to_string()
        )

    else:

        print("None")

    # ========================================================
    # APLICAR FILTRO EXCLUSIVAMENTE A LA VISUALIZACIÓN
    # ========================================================

    filtered_heatmap = heatmap_data.loc[
        included_states
    ].copy()

    filtered_proportions = proportions.loc[
        included_states
    ].copy()

    if filtered_heatmap.empty:

        raise ValueError(
            "Ningún estado cumple con el umbral "
            f"mínimo de {HEATMAP_MIN_PERCENTAGE}%."
        )

    # ========================================================
    # MOSTRAR PORCENTAJE REPRESENTADO EN LA FIGURA
    # ========================================================

    represented_percentage = (
        filtered_proportions.sum(
            axis=0,
            min_count=1
        )
    )

    print("\nPERCENTAGE REPRESENTED IN THE HEATMAP:")

    print(
        represented_percentage.round(2).to_string()
    )

    print(
        "\nLas proporciones conservan los denominadores "
        "nacionales originales."
    )

    print(
        "El filtro se aplica únicamente a la figura."
    )

    return (
        filtered_heatmap,
        filtered_proportions
    )


# ============================================================
# 4. CONFIGURACIÓN COMÚN DE LOS EJES
# ============================================================

def format_axes(ax):

    ax.spines["top"].set_visible(False)

    ax.spines["right"].set_visible(False)

    ax.spines["left"].set_linewidth(0.7)

    ax.spines["bottom"].set_linewidth(0.7)

    ax.tick_params(
        axis="both",
        direction="out",
        length=3,
        width=0.7
    )

    ax.set_axisbelow(True)


# ============================================================
# 5. ETIQUETAS DE LOS PANELES
# ============================================================

def add_panel_label(ax, label):

    ax.text(

        -0.16,

        1.02,

        label,

        transform=ax.transAxes,

        fontsize=10,

        fontweight="bold",

        fontfamily="Arial",

        ha="left",

        va="bottom"

    )

    


# ============================================================
# 6. PANEL A - CASOS CONFIRMADOS
# ============================================================

def draw_panel_a(ax, annual):

    years = annual.index.to_numpy()

    x = np.arange(len(years))

    bottom = np.zeros(len(years))

    # Orden de las barras desde abajo hacia arriba

    categories = [
        "DENV4",
        "DENV3",
        "DENV2",
        "DENV1",
        "Not serotyped"
    ]

    # ========================================================
    # BARRAS APILADAS
    # ========================================================

    for category in categories:

        values = annual[category].to_numpy()

        ax.bar(

            x,

            values,

            bottom=bottom,

            width=BAR_WIDTH,

            color=COLORS[category],

            edgecolor="white",

            linewidth=0.35,

            label=category,

            zorder=3

        )

        bottom += values

    # ========================================================
    # VALIDAR ALTURA TOTAL DE LAS BARRAS
    # ========================================================

    if not np.allclose(
        bottom,
        annual["Confirmed"].to_numpy()
    ):

        raise ValueError(
            "La altura de las barras no coincide "
            "con el total de casos confirmados."
        )

    # ========================================================
    # EJE X - AÑOS
    # ========================================================

    ax.set_xticks(x)

    ax.set_xticklabels(
        years.astype(str)
    )

    ax.set_xlabel(

        PANEL_A_XLABEL,

        labelpad=PANEL_A_XLABEL_PAD

    )

    ax.set_xlim(
        -0.5,
        len(years) - 0.5
    )

    # ========================================================
    # EJE Y - CASOS CONFIRMADOS
    # ========================================================

    ax.set_ylabel(

        "Confirmed cases",

        labelpad=4

    )

    # Ajustar automáticamente el límite si existen
    # valores superiores al máximo configurado.

    max_cases = annual["Confirmed"].max()

    confirmed_ymax = max(

        CONFIRMED_YMAX,

        np.ceil(
            max_cases * 1.05 / CONFIRMED_YSTEP
        ) * CONFIRMED_YSTEP

    )

    ax.set_ylim(
        0,
        confirmed_ymax
    )

    ax.yaxis.set_major_locator(
        MultipleLocator(CONFIRMED_YSTEP)
    )

    ax.yaxis.set_major_formatter(
        StrMethodFormatter("{x:,.0f}")
    )

    # ========================================================
    # TOTALES SOBRE LAS BARRAS
    # ========================================================

    for i, total in enumerate(annual["Confirmed"]):

        ax.text(

            x[i],

            total + confirmed_ymax * CONFIRMED_LABEL_OFFSET,

            f"{total:,.0f}",

            ha="center",

            va="bottom",

            fontsize=CONFIRMED_LABEL_FONTSIZE,

            color="black",

            zorder=6

        )

    # ========================================================
    # CUADRÍCULA
    # ========================================================

    ax.grid(

        axis="y",

        color="#E8E8E8",

        linewidth=0.4,

        zorder=0

    )

    format_axes(ax)

    # ========================================================
    # LEYENDA HORIZONTAL SIN TÍTULO
    # ========================================================

    handles, labels = ax.get_legend_handles_labels()

    legend_order = [
        "DENV1",
        "DENV2",
        "DENV3",
        "DENV4",
        "Not serotyped"
    ]

    order = [
        labels.index(category)
        for category in legend_order
    ]

    ax.legend(

        [handles[i] for i in order],

        [labels[i] for i in order],

        loc="upper left",

        bbox_to_anchor=(
            LEGEND_X,
            LEGEND_Y
        ),

        ncol=LEGEND_NCOL,

        frameon=False,

        fontsize=LEGEND_FONTSIZE,

        borderaxespad=0,

        handlelength=LEGEND_HANDLE_LENGTH,

        handleheight=1.0,

        handletextpad=LEGEND_HANDLE_TEXT_PAD,

        columnspacing=LEGEND_COLUMN_SPACING,

        labelspacing=0.5

    )

    add_panel_label(ax, "a")


# ============================================================
# 7. PANEL B - DISTRIBUCIÓN MENSUAL DE DENV3
# ============================================================

def draw_panel_b(
    ax,
    heatmap_data,
    proportions,
    monthly_totals
):

    # ========================================================
    # FILTRAR ESTADOS PARA LA VISUALIZACIÓN
    # ========================================================

    heatmap_data, proportions = filter_heatmap_states(
        heatmap_data,
        proportions
    )

    # ========================================================
    # MESES Y ESTADOS SELECCIONADOS
    # ========================================================

    months = heatmap_data.columns.to_numpy()

    states = heatmap_data.index.to_numpy()

    # ========================================================
    # SELECCIONAR CASOS ABSOLUTOS O PROPORCIONES
    # ========================================================

    if HEATMAP_USE_PERCENTAGES:

        plot_data = proportions

    else:

        plot_data = heatmap_data

    values = plot_data.to_numpy(dtype=float)

    # ========================================================
    # PALETA AZUL PERSONALIZADA
    # ========================================================

    if HEATMAP_CUSTOM_CMAP:

        cmap = LinearSegmentedColormap.from_list(

            "DENV3_Blues",

            HEATMAP_COLOR_POINTS,

            N=256

        )

    else:

        cmap = plt.get_cmap(
            HEATMAP_CMAP
        ).copy()

    # Color para datos faltantes

    cmap.set_bad(
        HEATMAP_MISSING_COLOR
    )

    # ========================================================
    # VALIDAR DATOS
    # ========================================================

    valid_values = values[
        np.isfinite(values)
    ]

    if valid_values.size == 0:

        raise ValueError(
            "No existen datos válidos para generar el heatmap."
        )

    # ========================================================
    # DEFINIR ESCALA DE COLOR
    # ========================================================

    if HEATMAP_USE_PERCENTAGES:

        vmin = HEATMAP_PERCENTAGE_MIN

        vmax = HEATMAP_PERCENTAGE_MAX

    else:

        vmin = 0

        vmax = max(
            1,
            valid_values.max()
        )

    # ========================================================
    # GENERAR HEATMAP CON CELDAS CUADRADAS
    # ========================================================
    #
    # aspect="equal" garantiza que las celdas tengan
    # la misma dimensión horizontal y vertical.
    #
    # ========================================================

    im = ax.imshow(

        values,

        cmap=cmap,

        aspect=HEATMAP_ASPECT,

        interpolation="nearest",

        origin="upper",

        vmin=vmin,

        vmax=vmax

    )

    # Alinear el heatmap con la parte superior
    # del espacio asignado al panel B.

    ax.set_anchor("N")

    # ========================================================
    # EJE X - MESES
    # ========================================================

    ax.set_xticks(
        np.arange(len(months))
    )

    ax.set_xticklabels(

        months.astype(str),

        fontsize=HEATMAP_MONTH_FONTSIZE

    )

    ax.tick_params(

        axis="x",

        which="major",

        pad=3

    )

    # ========================================================
    # AGREGAR n DEBAJO DE CADA MES
    # ========================================================
    #
    # Los valores de n corresponden al total nacional
    # mensual, incluyendo los estados no graficados.
    #
    # ========================================================

    if HEATMAP_SHOW_MONTHLY_N:

        for j, month in enumerate(months):

            total = monthly_totals.loc[month]

            if pd.isna(total):

                n_label = "(n=—)"

            else:

                n_label = f"(n={total:,.0f})"

            ax.annotate(

                n_label,

                xy=(j, 0),

                xycoords=ax.get_xaxis_transform(),

                #xytext=(0, -13),
                xytext=(0, -10),

                textcoords="offset points",

                ha="center",

                va="top",

                fontsize=HEATMAP_N_FONTSIZE,

                color="black",

                annotation_clip=False

            )

    # ========================================================
    # TÍTULO DEL EJE X
    # ========================================================

    ax.set_xlabel(

        f"Months of {HEATMAP_YEAR}",

        labelpad=13 if HEATMAP_SHOW_MONTHLY_N else 3

    )

    # ========================================================
    # EJE Y - ESTADOS
    # ========================================================

    ax.set_yticks(
        np.arange(len(states))
    )

    ax.set_yticklabels(

        [state.title() for state in states],

        fontsize=HEATMAP_STATE_FONTSIZE

    )

    ax.tick_params(

        axis="y",

        which="major",

        pad=4

    )

    # ========================================================
    # TÍTULO STATE - POSICIÓN PERSONALIZADA
    # ========================================================
    ax.set_ylabel(
        HEATMAP_YLABEL,
        fontsize=HEATMAP_YLABEL_FONTSIZE,
        rotation=90,
        labelpad=5
    )
        # ========================================================
        # SEPARACIÓN ENTRE CELDAS
        # ========================================================

    ax.set_xticks(

            np.arange(-0.5, len(months), 1),

            minor=True

        )

    ax.set_yticks(

        np.arange(-0.5, len(states), 1),

        minor=True

    )

    ax.grid(

        which="minor",

        color="white",

        linestyle="-",

        linewidth=HEATMAP_LINEWIDTH

    )

    ax.tick_params(

        which="minor",

        bottom=False,

        left=False

    )

    ax.tick_params(

        axis="both",

        which="major",

        length=0

    )

    for spine in ax.spines.values():

        spine.set_visible(False)

    # ========================================================
    # BARRA DE COLOR
    # ========================================================

    cax = ax.inset_axes([

        HEATMAP_COLORBAR_X,

        HEATMAP_COLORBAR_Y,

        HEATMAP_COLORBAR_WIDTH,

        HEATMAP_COLORBAR_HEIGHT

    ])

    cbar = ax.figure.colorbar(

        im,

        cax=cax

    )

    # ========================================================
    # BARRA DE COLOR - PROPORCIONES
    # ========================================================

    if HEATMAP_USE_PERCENTAGES:

        cbar.set_label(

            f"Proportion of {HEATMAP_SEROTYPE} cases (%)",

            fontsize=HEATMAP_COLORBAR_FONTSIZE,

            rotation=270,

            labelpad=HEATMAP_COLORBAR_LABEL_PAD

        )

        cbar.set_ticks(

            np.arange(

                HEATMAP_PERCENTAGE_MIN,

                HEATMAP_PERCENTAGE_MAX + 1,

                HEATMAP_PERCENTAGE_STEP

            )

        )

        cbar.ax.yaxis.set_major_formatter(

            StrMethodFormatter("{x:.0f}")

        )

    # ========================================================
    # BARRA DE COLOR - CASOS ABSOLUTOS
    # ========================================================

    else:

        cbar.set_label(

            f"Serotyped cases - {HEATMAP_SEROTYPE}",

            fontsize=HEATMAP_COLORBAR_FONTSIZE,

            rotation=270,

            labelpad=HEATMAP_COLORBAR_LABEL_PAD

        )

        cbar.ax.yaxis.set_major_formatter(

            StrMethodFormatter("{x:,.0f}")

        )

    cbar.ax.tick_params(

        labelsize=HEATMAP_COLORBAR_FONTSIZE,

        width=0.5,

        length=2

    )

    cbar.outline.set_linewidth(0.5)

    add_panel_label(ax, "b")


# ============================================================
# 8. PROGRAMA PRINCIPAL
# ============================================================

def main():

    parser = argparse.ArgumentParser(

        description=(

            "Genera figuras epidemiológicas de dengue "

            "con proporciones mensuales de DENV3, "

            "filtrado de estados y heatmap compacto."

        )

    )

    parser.add_argument(

        "--excel",

        default=str(EXCEL_FILE)

    )

    parser.add_argument(

        "--sheet",

        default=SHEET_NAME

    )

    parser.add_argument(

        "--sheet-b",

        default=SHEET_NAME_B

    )

    parser.add_argument(

        "--outdir",

        default=None

    )

    args = parser.parse_args()

    excel = (

        Path(args.excel)

        .expanduser()

        .resolve()

    )

    if not excel.exists():

        raise FileNotFoundError(

            f"No se encontró el archivo:\n{excel}"

        )

    if args.outdir:

        outdir = (

            Path(args.outdir)

            .expanduser()

            .resolve()

        )

    else:

        outdir = excel.parent / "imgs"

    outdir.mkdir(

        parents=True,

        exist_ok=True

    )

    # ========================================================
    # PROCESAMIENTO - PANEL A
    # ========================================================

    annual = load_data(

        excel,

        args.sheet

    )

    # ========================================================
    # PROCESAMIENTO - PANEL B
    # ========================================================

    if INCLUDE_PANEL_B:

        heatmap_data = load_state_data(

            excel,

            args.sheet_b

        )

        proportions, monthly_totals = (

            calculate_monthly_proportions(

                heatmap_data

            )

        )

        # ====================================================
        # CASOS ABSOLUTOS
        # ====================================================

        print("\n" + "=" * 75)

        print(

            f"MONTHLY {HEATMAP_SEROTYPE} CASES "

            f"BY STATE - {HEATMAP_YEAR}"

        )

        print("=" * 75)

        print(

            heatmap_data.to_string()

        )

        # ====================================================
        # TOTALES MENSUALES NACIONALES
        # ====================================================

        print("\n" + "=" * 75)

        print("MONTHLY DENV3 TOTALS")

        print("=" * 75)

        print(

            monthly_totals.to_string()

        )

        # ====================================================
        # PROPORCIONES MENSUALES
        # ====================================================

        print("\n" + "=" * 75)

        print("MONTHLY DENV3 PROPORTIONS (%)")

        print("=" * 75)

        print(

            proportions.round(2).to_string()

        )

        # ====================================================
        # VALIDACIÓN DE PORCENTAJES
        # ====================================================

        percentage_totals = proportions.sum(

            axis=0,

            min_count=1

        )

        validation = pd.DataFrame({

            "DENV3_cases": monthly_totals,

            "Sum_percentage": percentage_totals

        })

        validation.index.name = "Month"

        print("\n" + "=" * 75)

        print("MONTHLY PERCENTAGE VALIDATION")

        print("=" * 75)

        print(

            validation.round(4).to_string()

        )

        # ====================================================
        # TOTALES ANUALES POR ESTADO
        # ====================================================

        state_totals = heatmap_data.sum(

            axis=1,

            min_count=1

        )

        print("\nANNUAL DENV3 TOTALS BY STATE")

        print(

            state_totals.to_string()

        )

        # ====================================================
        # COMPARAR CASOS DENV3 ENTRE AMBAS HOJAS
        # ====================================================

        if HEATMAP_YEAR in annual.index:

            national_total = annual.loc[

                HEATMAP_YEAR,

                HEATMAP_SEROTYPE

            ]

            state_total = monthly_totals.sum(

                min_count=1

            )

            difference = national_total - state_total

            print("\n" + "=" * 75)

            print(

                f"COMPARISON BETWEEN SHEETS - {HEATMAP_YEAR}"

            )

            print("=" * 75)

            print(

                f"Hoja1 DENV3:   {national_total:,.0f}"

            )

            print(

                f"panel_b DENV3: {state_total:,.0f}"

            )

            print(

                f"Difference:    {difference:,.0f}"

            )

            if difference != 0:

                print(

                    "\nADVERTENCIA: Los totales DENV3 "

                    "no coinciden entre ambas hojas."

                )

        # ====================================================
        # IDENTIFICAR ESTADOS SIN REGISTROS DENV3
        # ====================================================

        missing_states = heatmap_data.index[

            heatmap_data.isna().all(axis=1)

        ]

        if len(missing_states) > 0:

            print(

                "\nESTADOS SIN FILA DENV3:"

            )

            for state in missing_states:

                print(f"  - {state}")

            print(

                "\nLas proporciones se calcularon con "

                "los casos disponibles en panel_b."

            )

    # ========================================================
    # MOSTRAR RESULTADOS NACIONALES
    # ========================================================

    print("\n" + "=" * 75)

    print("ANNUAL DENGUE CASES")

    print("=" * 75)

    print(

        annual[

            SEROTYPES + [

                "Serotyped",

                "Confirmed",

                "Not serotyped"

            ]

        ].to_string()

    )

    print("\n" + "=" * 75)

    print("RELATIVE FREQUENCIES (%)")

    print("=" * 75)

    frequency_cols = [

        "DENV1_freq",

        "DENV2_freq",

        "DENV3_freq",

        "DENV4_freq",

        "Not serotyped_freq",

        "Serotyped_freq"

    ]

    print(

        (

            annual[frequency_cols] * 100

        ).round(2).to_string()

    )

    # ========================================================
    # CREAR FIGURA
    # ========================================================

    if INCLUDE_PANEL_B:

        fig, axes = plt.subplots(

            2,

            1,

            figsize=FIGSIZE_TWO_PANELS,

            gridspec_kw={

                "height_ratios": PANEL_HEIGHT_RATIOS,

                "hspace": PANEL_HSPACE

            }

        )

        # Panel a

        draw_panel_a(

            axes[0],

            annual

        )

        # Panel b

        draw_panel_b(

            axes[1],

            heatmap_data,

            proportions,

            monthly_totals

        )

    else:

        fig, ax = plt.subplots(

            figsize=FIGSIZE

        )

        draw_panel_a(

            ax,

            annual

        )

    # ========================================================
    # MÁRGENES
    # ========================================================

    fig.subplots_adjust(

    left=0.16,

    right=0.86,

    top=0.96,

    bottom=0.19 if not INCLUDE_PANEL_B else 0.16)

    # ========================================================
    # AJUSTAR DIMENSIONES DEL HEATMAP
    # ========================================================
    #
    # Garantizar que el panel B tenga el mismo ancho
    # que el panel A, manteniendo las celdas cuadradas.
    #
    # La altura se calcula a partir del número de estados
    # y meses realmente representados.
    #
    # ========================================================

    if INCLUDE_PANEL_B and HEATMAP_ASPECT == "equal":

        ax_a = axes[0]

        ax_b = axes[1]

        # Posición original asignada por GridSpec

        pos_a = ax_a.get_position(original=True)

        pos_b = ax_b.get_position(original=True)

        # Dimensiones de la figura en pulgadas

        fig_width, fig_height = fig.get_size_inches()

        # Dimensiones reales de la matriz graficada

        n_states, n_months = (
            ax_b.images[0].get_array().shape
        )

        # Ancho del panel A en pulgadas

        panel_width_inches = (
            pos_a.width * fig_width
        )

        # Altura necesaria para obtener celdas cuadradas

        required_height_inches = (

            panel_width_inches

            * n_states

            / n_months

        )

        # Convertir a coordenadas relativas de la figura

        required_height = (

            required_height_inches

            / fig_height

        )

        # Mantener alineados los límites horizontales

        ax_b.set_position([

            pos_a.x0,

            pos_b.y1 - required_height,

            pos_a.width,

            required_height

        ])

    # ========================================================
    # EXPORTACIÓN
    # ========================================================

    stamp = datetime.now().strftime(

        "%Y%m%d_%H%M%S"

    )

    mode = (

        "proportions"

        if HEATMAP_USE_PERCENTAGES

        else "absolute"

    )

    if not INCLUDE_PANEL_B:

        mode = "panel_a"

    elif HEATMAP_FILTER_STATES:

        threshold_name = (

            f"{HEATMAP_MIN_PERCENTAGE:g}"

            .replace(".", "p")

        )

        mode = (

            f"{mode}_min{threshold_name}pct"

        )

    base = (

        outdir

        / f"Fig_dengue_cases_v6_{mode}_{stamp}"

    )

    png = base.with_suffix(".png")

    pdf = base.with_suffix(".pdf")

    csv = base.with_suffix(".csv")

    # ========================================================
    # PNG - 600 DPI
    # ========================================================
    # ========================================================
    # PNG - 600 DPI - DIMENSIONES DE 15 x 10 CM
    # ========================================================

    fig.savefig(

        png,

        dpi=DPI,

        bbox_inches=None,

        pad_inches=0,

        facecolor="white",

        metadata={

            "Software": "Python/Matplotlib"

        }

    )

    # ========================================================
    # PDF VECTORIAL - OPCIONAL
    # ========================================================

    if EXPORT_PDF:

        fig.savefig(

            pdf,

            dpi=DPI,

            bbox_inches="tight",

            pad_inches=0.03,

            facecolor="white"

        )


    # ========================================================
    # CSV ANUAL - OPCIONAL
    # ========================================================

    if EXPORT_ANNUAL_CSV:

        annual.to_csv(

            csv,

            index=True,

            float_format="%.8f"

        )

    # ========================================================
    # EXPORTACIÓN DE DATOS DEL HEATMAP
    # ========================================================
    #
    # Los CSV conservan TODOS los estados originales.
    # El filtrado solo afecta la figura.
    #
    # ========================================================

    if INCLUDE_PANEL_B:

        # CSV 1 - CASOS ABSOLUTOS

        heatmap_csv = (

            outdir

            / f"Heatmap_DENV3_absolute_{HEATMAP_YEAR}_{stamp}.csv"

        )

        heatmap_data.to_csv(

            heatmap_csv,

            index=True,

            encoding="utf-8-sig",

            na_rep="",

            float_format="%.0f"

        )

        # CSV 2 - PROPORCIONES MENSUALES

        proportions_csv = (

            outdir

            / f"Heatmap_DENV3_proportions_{HEATMAP_YEAR}_{stamp}.csv"

        )

        proportions.to_csv(

            proportions_csv,

            index=True,

            encoding="utf-8-sig",

            na_rep="",

            float_format="%.6f"

        )

        # CSV 3 - TOTALES MENSUALES Y VALIDACIÓN

        monthly_totals_csv = (

            outdir

            / f"Heatmap_DENV3_monthly_totals_{HEATMAP_YEAR}_{stamp}.csv"

        )

        validation.to_csv(

            monthly_totals_csv,

            index=True,

            encoding="utf-8-sig",

            na_rep="",

            float_format="%.6f"

        )

    plt.close(fig)

    # ========================================================
    # ARCHIVOS GENERADOS
    # ========================================================

    print("\n" + "=" * 75)

    print("ARCHIVOS GENERADOS")

    print("=" * 75)

    print(f"\nPNG (600 DPI):\n{png}")

    if EXPORT_PDF:

        print(f"\nPDF vectorial:\n{pdf}")

    if EXPORT_ANNUAL_CSV:

        print(f"\nCSV anual:\n{csv}")

    if INCLUDE_PANEL_B:

        print(

            f"\nCSV Casos absolutos:\n{heatmap_csv}"

        )

        print(

            f"\nCSV Proporciones mensuales:\n{proportions_csv}"

        )

        print(

            f"\nCSV Totales mensuales:\n{monthly_totals_csv}"

        )


if __name__ == "__main__":

    main()