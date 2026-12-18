from pathlib import Path
from datetime import datetime
import argparse
import re
import unicodedata

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.colors import Normalize, LinearSegmentedColormap
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath


# ============================================================
# FIGURA 4 - FONDOS MUTACIONALES DE DENV3
# VERSION 2
# Code: Alida Zárate - Dec 2026
# ============================================================
#
# Ejecutar:
# python Fig_dengue_4.py
# environment env_dengue.yml
#
# ============================================================


# ============================================================
# 1. CONFIGURACIÓN GENERAL
# ============================================================

BASE_DIR = Path(__file__).resolve().parent

EXCEL_FILE = BASE_DIR / "Datos_Figura_4.xlsx"

SHEET_A = "A"
SHEET_B = "B"

DPI = 600


#FIGSIZE = (6.5, 5.8)
# Dimensiones de la figura en centímetros

FIG_WIDTH_CM = 16.0
FIG_HEIGHT_CM = 11.0

FIGSIZE = (
    FIG_WIDTH_CM / 2.54,
    FIG_HEIGHT_CM / 2.54
)

SHOW_COUNTS_A = False
SHOW_COUNTS_B = True

SHOW_PANEL_TITLES = True

EXPORT_PDF = False


# ============================================================
# 2. DIMENSIONES DE LAS TABLAS
# ============================================================

# Mismos anchos para ambos paneles

LABEL_W = 3.25
COL_W = 1.125

TOTAL_W = LABEL_W + 6 * COL_W

# Altura relativa de las filas de datos

ROW_H_A = 0.60
ROW_H_B = 0.90

# Altura de los tres niveles de encabezados

HEADER_LEVEL_1 = 0.38
HEADER_LEVEL_2 = 0.34
HEADER_LEVEL_3 = 0.28

HEADER_H = (
    HEADER_LEVEL_1
    + HEADER_LEVEL_2
    + HEADER_LEVEL_3
)

# Márgenes de la figura

FIG_LEFT = 0.025
FIG_RIGHT = 0.985
FIG_TOP = 0.94
FIG_BOTTOM = 0.12

# Separación vertical entre paneles

PANEL_SPACE = 0.15

# ============================================================
# 3. TAMAÑOS DE LETRA
# ============================================================

FONT_FAMILY = "Arial"

PANEL_LABEL_FONTSIZE = 10
PANEL_TITLE_FONTSIZE = 7.5

MUTATION_FONTSIZE = 6.8

HEADER_FONTSIZE = 6.5
GROUP_FONTSIZE = 7.0
COHORT_FONTSIZE = 6.7
SAMPLE_FONTSIZE = 6.2

FREQUENCY_FONTSIZE = 6.6
COUNT_FONTSIZE = 6.6

LINE_SPACING = 1.00

# Margen interior de las etiquetas de mutaciones

CELL_PADDING = 0.08

# Proporción del ancho disponible para ajustar texto
# Aumentar para aprovechar más espacio horizontal

TEXT_WIDTH_FACTOR = 0.97


# ============================================================
# 4. CONFIGURACIÓN DE COLORES
# ============================================================

CMAP = LinearSegmentedColormap.from_list(
    "Reds_suave",
    plt.cm.Reds(np.linspace(0.02, 0.70, 256))
)

NORM = Normalize(
    vmin=0,
    vmax=100
)

HEADER_COLOR = "#F2F2F2"
ROW_HEADER_COLOR = "#F7F7F7"

MISSING_COLOR = "#FFFFFF"

EDGE_COLOR = "#9A9A9A"
EDGE_WIDTH = 0.45

WHITE_TEXT_THRESHOLD = 60


# ============================================================
# 5. CONFIGURACIÓN ESTÉTICA
# ============================================================

plt.rcParams.update({

    "font.family": FONT_FAMILY,
    "font.size": 7,

    "axes.labelsize": 7,

    "xtick.labelsize": 6,
    "ytick.labelsize": 6,

    "pdf.fonttype": 42,
    "ps.fonttype": 42,

    "figure.facecolor": "white",
    "savefig.facecolor": "white"

})


# ============================================================
# 6. FUNCIONES AUXILIARES
# ============================================================

def normalize_text(value):

    text = str(value).strip()

    text = unicodedata.normalize(
        "NFKD",
        text
    )

    text = "".join(
        char for char in text
        if not unicodedata.combining(char)
    )

    text = (
        text.replace("–", "-")
        .replace("—", "-")
        .replace("\n", " ")
    )

    text = re.sub(
        r"\s+",
        " ",
        text
    )

    return text.casefold()


def format_percentage(value):

    if pd.isna(value):
        return "—"

    if np.isclose(value, 0):
        return "0%"

    if np.isclose(value, 100):
        return "100%"

    return f"{value:.1f}%"


def extract_sample_size(header):

    match = re.search(
        r"n\s*=\s*(\d+)",
        str(header),
        flags=re.IGNORECASE
    )

    if match is None:

        raise ValueError(
            f"No se encontró el tamaño de muestra "
            f"en el encabezado: {header}"
        )

    return int(match.group(1))


# ============================================================
# 7. AJUSTE AUTOMÁTICO DEL TEXTO DE MUTACIONES
# ============================================================
#
# Calcula el ancho real del texto considerando:
#
# - Fuente Arial
# - Tamaño de letra
# - Negritas
# - Ancho físico de la columna
# - Dimensiones de la figura
#
# No fuerza dos mutaciones por línea.
# No divide una mutación individual.
#
# ============================================================

def wrap_mutations(text, fontsize=MUTATION_FONTSIZE):

    text = " ".join(str(text).split())

    parts = [
        part.strip()
        for part in text.split("+")
    ]

    if len(parts) == 1:
        return text

    # Ancho físico del área de dibujo en pulgadas

    axes_width_inches = (
        FIGSIZE[0]
        * (FIG_RIGHT - FIG_LEFT)
    )

    # Convertir el ancho de la columna a puntos

    available_width = (
        (LABEL_W - 2 * CELL_PADDING)
        / TOTAL_W
        * axes_width_inches
        * 72
        * TEXT_WIDTH_FACTOR
    )

    font = FontProperties(
        family=FONT_FAMILY,
        weight="bold",
        size=fontsize
    )

    def measure_width(string):

        path = TextPath(
            (0, 0),
            string,
            prop=font,
            size=fontsize
        )

        return path.get_extents().width

    lines = []
    current_line = ""

    for i, part in enumerate(parts):

        # Mantener el signo + al final de cada mutación,
        # excepto en la última.

        token = (
            part + " +"
            if i < len(parts) - 1
            else part
        )

        candidate = (
            f"{current_line} {token}"
            if current_line
            else token
        )

        if (
            not current_line
            or measure_width(candidate) <= available_width
        ):

            current_line = candidate

        else:

            lines.append(current_line)
            current_line = token

    if current_line:
        lines.append(current_line)

    return "\n".join(lines)


# ============================================================
# 8. INTERPRETAR LOS VALORES DEL EXCEL
# ============================================================

def parse_cell(value, cohort_n):

    if pd.isna(value):

        return {
            "count": np.nan,
            "n": cohort_n,
            "percentage": np.nan
        }

    text = str(value).strip()

    if text in {"", "—", "-", "NA", "N/A"}:

        return {
            "count": np.nan,
            "n": cohort_n,
            "percentage": np.nan
        }

    # Formato: 7/11 (63.6%)

    fraction = re.search(
        r"(\d+)\s*/\s*(\d+)",
        text
    )

    if fraction:

        count = int(fraction.group(1))
        n = int(fraction.group(2))

        if n != cohort_n:

            raise ValueError(
                f"El denominador de '{value}' no coincide "
                f"con el encabezado n={cohort_n}."
            )

        if n <= 0 or count > n:

            raise ValueError(
                f"Conteo o denominador inválido: {value}"
            )

        percentage = 100.0 * count / n

        pct_match = re.search(
            r"(\d+(?:[.,]\d+)?)\s*%",
            text
        )

        if pct_match:

            reported_pct = float(
                pct_match.group(1).replace(",", ".")
            )

            if abs(reported_pct - percentage) > 0.11:

                raise ValueError(
                    f"El porcentaje de '{value}' "
                    f"no coincide con {count}/{n}."
                )

        return {
            "count": count,
            "n": n,
            "percentage": percentage
        }

    # Formato: 0%, 50%, 100%

    pct_match = re.fullmatch(
        r"(\d+(?:[.,]\d+)?)\s*%",
        text
    )

    if pct_match:

        percentage = float(
            pct_match.group(1).replace(",", ".")
        )

    else:

        try:

            number = float(
                text.replace(",", ".")
            )

        except ValueError:

            raise ValueError(
                f"No se pudo interpretar la celda: {value}"
            )

        if 0 <= number <= 1:
            percentage = number * 100

        else:
            percentage = number

    if not 0 <= percentage <= 100:

        raise ValueError(
            f"Porcentaje fuera del intervalo 0-100: {value}"
        )

    estimated_count = int(
        round(percentage * cohort_n / 100)
    )

    calculated_pct = (
        100.0 * estimated_count / cohort_n
        if cohort_n > 0
        else np.nan
    )

    if (
        cohort_n > 0
        and abs(calculated_pct - percentage) <= 0.11
    ):

        count = estimated_count

    else:

        count = np.nan

    return {
        "count": count,
        "n": cohort_n,
        "percentage": percentage
    }


# ============================================================
# 9. COLORES DE LAS CELDAS
# ============================================================

def heat_color(value):

    if pd.isna(value):
        return MISSING_COLOR

    return CMAP(NORM(value))


def text_color(value):

    if pd.isna(value):
        return "black"

    return (
        "white"
        if value >= WHITE_TEXT_THRESHOLD
        else "black"
    )


def text_weight(value):

    if pd.isna(value):
        return "normal"

    return (
        "bold"
        if value >= WHITE_TEXT_THRESHOLD
        else "normal"
    )


# ============================================================
# 10. FUNCIÓN GENERAL PARA DIBUJAR CELDAS
# ============================================================

def draw_cell(
    ax,
    x,
    y,
    w,
    h,
    text="",
    facecolor="white",
    edgecolor=EDGE_COLOR,
    lw=EDGE_WIDTH,
    fontsize=6.5,
    weight="normal",
    ha="center",
    va="center",
    color="black"
):

    ax.add_patch(

        Rectangle(
            (x, y),
            w,
            h,
            facecolor=facecolor,
            edgecolor=edgecolor,
            linewidth=lw
        )

    )

    ax.text(

        x + (
            w / 2
            if ha == "center"
            else CELL_PADDING
        ),

        y + h / 2,

        text,

        ha=ha,
        va=va,

        fontsize=fontsize,
        fontfamily=FONT_FAMILY,

        weight=weight,
        color=color,

        linespacing=LINE_SPACING

    )


# ============================================================
# 11. DIBUJAR CELDAS CON FRECUENCIAS
# ============================================================

def draw_frequency_cell(
    ax,
    x,
    y,
    w,
    h,
    cell,
    show_counts=False
):

    p = cell["percentage"]
    count = cell["count"]
    n = cell["n"]

    bg_color = heat_color(p)
    fg_color = text_color(p)

    weight = text_weight(p)

    draw_cell(
        ax,
        x,
        y,
        w,
        h,
        text="",
        facecolor=bg_color
    )

    # Datos faltantes

    if pd.isna(p):

        ax.text(
            x + w / 2,
            y + h / 2,
            "—",
            ha="center",
            va="center",
            fontsize=FREQUENCY_FONTSIZE
        )

        return

    # Conteo y porcentaje

    if show_counts and not pd.isna(count):

        ax.text(
            x + w / 2,
            y + h * 0.66,
            f"{int(count)}/{int(n)}",
            ha="center",
            va="center",
            fontsize=COUNT_FONTSIZE,
            weight="bold",
            color=fg_color
        )

        ax.text(
            x + w / 2,
            y + h * 0.34,
            format_percentage(p),
            ha="center",
            va="center",
            fontsize=FREQUENCY_FONTSIZE,
            color=fg_color
        )

    # Únicamente porcentaje

    else:

        ax.text(
            x + w / 2,
            y + h / 2,
            format_percentage(p),
            ha="center",
            va="center",
            fontsize=FREQUENCY_FONTSIZE,
            weight=weight,
            color=fg_color
        )


# ============================================================
# 12. LECTURA GENERAL DE LAS HOJAS
# ============================================================

def load_sheet(excel, sheet_name):

    df = pd.read_excel(
        excel,
        sheet_name=sheet_name
    )

    df.columns = (
        df.columns.astype(str).str.strip()
    )

    df = df.dropna(
        axis=0,
        how="all"
    )

    df = df.dropna(
        axis=1,
        how="all"
    )

    df = df.loc[
        :,
        ~df.columns.str.startswith("Unnamed:")
    ]

    if df.shape[1] != 7:

        raise ValueError(
            f"La hoja {sheet_name} debe tener "
            f"7 columnas: una de mutaciones y "
            f"seis cohortes.\n"
            f"Columnas encontradas: {df.columns.tolist()}"
        )

    df = df.dropna(
        subset=[df.columns[0]]
    ).reset_index(drop=True)

    return df


# ============================================================
# 13. PROCESAMIENTO GENERAL DE COHORTES
# ============================================================

def process_cohorts(df, expected_columns):

    selected_columns = []
    sample_sizes = []

    for first, second in expected_columns:

        target = normalize_text(
            f"{first} {second}"
        )

        matches = [

            col for col in df.columns[1:]

            if normalize_text(col).startswith(
                target + " "
            )

            or normalize_text(col).startswith(
                target + "("
            )

        ]

        if len(matches) != 1:

            raise ValueError(
                f"No se encontró una columna única "
                f"para {first} {second}.\n"
                f"Columnas: {df.columns.tolist()}"
            )

        col = matches[0]

        selected_columns.append(col)

        sample_sizes.append(
            extract_sample_size(col)
        )

    rows = []

    for _, row in df.iterrows():

        mutation = str(
            row.iloc[0]
        ).strip()

        cells = [

            parse_cell(row[col], n)

            for col, n in zip(
                selected_columns,
                sample_sizes
            )

        ]

        rows.append({

            "mutation": mutation,

            "cells": cells

        })

    return rows, sample_sizes


# ============================================================
# 14. PROCESAMIENTO DEL PANEL A
# ============================================================

def make_panel_a(df):

    expected_columns = [

        ("Mar-Apr", "YUC"),
        ("Mar-Apr", "QR"),
        ("Mar-Apr", "INT"),

        ("Jun-Aug", "YUC"),
        ("Jun-Aug", "QR"),
        ("Jun-Aug", "INT")

    ]

    display_names = [

        "Yucatán",
        "Q. Roo",
        "International",

        "Yucatán",
        "Q. Roo",
        "International"

    ]

    rows, sample_sizes = process_cohorts(
        df,
        expected_columns
    )

    return {

        "rows": rows,

        "names": display_names,

        "sample_sizes": sample_sizes

    }


# ============================================================
# 15. PROCESAMIENTO DEL PANEL B
# ============================================================

def make_panel_b(df):

    expected_columns = [

        ("Nicaragua", "2008-2014"),
        ("Mexico", "2019"),
        ("Mexico", "2021"),
        ("Mexico", "2022"),
        ("Mexico", "2023"),
        ("Internacional", "2022-2023")

    ]

    display_names = [

        "Nicaragua",
        "Mexico",
        "Mexico",
        "Mexico",
        "Mexico",
        "International"

    ]

    display_years = [

        "2008–2014",
        "2019",
        "2021",
        "2022",
        "2023",
        "2022–2023"

    ]

    rows, sample_sizes = process_cohorts(
        df,
        expected_columns
    )

    return {

        "rows": rows,

        "names": display_names,

        "years": display_years,

        "sample_sizes": sample_sizes

    }


# ============================================================
# 16. ETIQUETAS Y TÍTULOS DE LOS PANELES
# ============================================================

def add_panel_label(ax, label):

    ax.annotate(
        label,
        xy=(0, 1),
        xycoords="axes fraction",
        xytext=(0, 2),
        textcoords="offset points",
        ha="left",
        va="bottom",
        fontsize=PANEL_LABEL_FONTSIZE,
        fontweight="bold",
        fontfamily=FONT_FAMILY
    )


def add_panel_title(ax, title):

    if SHOW_PANEL_TITLES:

        ax.annotate(
            title,
            xy=(0.045, 1),
            xycoords="axes fraction",
            xytext=(0, 2),
            textcoords="offset points",
            ha="left",
            va="bottom",
            fontsize=PANEL_TITLE_FONTSIZE,
            fontweight="bold"
        )


# ============================================================
# 17. DIBUJAR FILAS DE MUTACIONES
# ============================================================
#
# Ambos paneles utilizan exactamente la misma función.
# Esto garantiza el mismo tamaño y estilo de letra.
#
# ============================================================

def draw_mutation_rows(
    ax,
    rows,
    y0,
    row_h,
    show_counts
):

    for i, row in enumerate(rows):

        y = (
            y0
            - HEADER_H
            - (i + 1) * row_h
        )

        mutation = wrap_mutations(
            row["mutation"],
            fontsize=MUTATION_FONTSIZE
        )

        draw_cell(
            ax,
            0,
            y,
            LABEL_W,
            row_h,
            mutation,
            facecolor=ROW_HEADER_COLOR,
            fontsize=MUTATION_FONTSIZE,
            weight="bold",
            ha="left"
        )

        for j, cell in enumerate(row["cells"]):

            x = LABEL_W + j * COL_W

            draw_frequency_cell(
                ax,
                x,
                y,
                COL_W,
                row_h,
                cell,
                show_counts=show_counts
            )


# ============================================================
# 18. PANEL A
# ============================================================

def draw_panel_a(ax, data):

    rows = data["rows"]
    names = data["names"]
    sample_sizes = data["sample_sizes"]

    total_h = (
        HEADER_H
        + len(rows) * ROW_H_A
    )

    ax.set_xlim(0, TOTAL_W)
    ax.set_ylim(0, total_h)

    ax.axis("off")

    add_panel_label(
        ax,
        "a"
    )

    add_panel_title(
        ax,
        "3III_B.3.2 spatiotemporal variation"
    )

    y0 = total_h

    # Encabezado de mutaciones

    draw_cell(
        ax,
        0,
        y0 - HEADER_H,
        LABEL_W,
        HEADER_H,
        "Mutation / mutational background",
        facecolor=HEADER_COLOR,
        fontsize=HEADER_FONTSIZE,
        weight="bold"
    )

    # Encabezados agrupados por periodo

    periods = [
        "Mar–Apr 2023",
        "Jun–Aug 2023"
    ]

    for i, period in enumerate(periods):

        x = LABEL_W + i * 3 * COL_W

        draw_cell(
            ax,
            x,
            y0 - HEADER_LEVEL_1,
            3 * COL_W,
            HEADER_LEVEL_1,
            period,
            facecolor=HEADER_COLOR,
            fontsize=GROUP_FONTSIZE,
            weight="bold"
        )

    # Regiones y tamaños de muestra

    for j in range(6):

        x = LABEL_W + j * COL_W

        draw_cell(
            ax,
            x,
            y0 - HEADER_LEVEL_1 - HEADER_LEVEL_2,
            COL_W,
            HEADER_LEVEL_2,
            names[j],
            fontsize=COHORT_FONTSIZE,
            weight="bold"
        )

        draw_cell(
            ax,
            x,
            y0 - HEADER_H,
            COL_W,
            HEADER_LEVEL_3,
            f"n = {sample_sizes[j]}",
            fontsize=SAMPLE_FONTSIZE
        )

    # Filas de mutaciones

    draw_mutation_rows(
        ax,
        rows,
        y0,
        ROW_H_A,
        SHOW_COUNTS_A
    )


# ============================================================
# 19. PANEL B
# ============================================================

def draw_panel_b(ax, data):

    rows = data["rows"]
    names = data["names"]
    years = data["years"]
    sample_sizes = data["sample_sizes"]

    total_h = (
        HEADER_H
        + len(rows) * ROW_H_B
    )

    ax.set_xlim(0, TOTAL_W)
    ax.set_ylim(0, total_h)

    ax.axis("off")

    add_panel_label(
        ax,
        "b"
    )

    add_panel_title(
        ax,
        "3III_C.2.1 temporal distribution of mutational backgrounds"
    )

    y0 = total_h

    # Encabezado de mutaciones

    draw_cell(
        ax,
        0,
        y0 - HEADER_H,
        LABEL_W,
        HEADER_H,
        "Mutational background",
        facecolor=HEADER_COLOR,
        fontsize=HEADER_FONTSIZE,
        weight="bold"
    )

    # Encabezados de cohortes

    for j in range(6):

        x = LABEL_W + j * COL_W

        # País

        draw_cell(
            ax,
            x,
            y0 - HEADER_LEVEL_1,
            COL_W,
            HEADER_LEVEL_1,
            names[j],
            facecolor=HEADER_COLOR,
            fontsize=COHORT_FONTSIZE,
            weight="bold"
        )

        # Año

        draw_cell(
            ax,
            x,
            y0 - HEADER_LEVEL_1 - HEADER_LEVEL_2,
            COL_W,
            HEADER_LEVEL_2,
            years[j],
            fontsize=COHORT_FONTSIZE,
            weight="bold"
        )

        # Tamaño de muestra

        draw_cell(
            ax,
            x,
            y0 - HEADER_H,
            COL_W,
            HEADER_LEVEL_3,
            f"n = {sample_sizes[j]}",
            fontsize=SAMPLE_FONTSIZE
        )

    # Filas de fondos mutacionales

    draw_mutation_rows(
        ax,
        rows,
        y0,
        ROW_H_B,
        SHOW_COUNTS_B
    )


# ============================================================
# 20. BARRA DE COLOR COMPARTIDA
# ============================================================

def draw_colorbar(fig):

    cax = fig.add_axes([

        0.30,   # Posición horizontal

        0.095,  # Posición vertical

        0.40,   # Ancho

        0.015   # Altura

    ])

    cb = fig.colorbar(

        ScalarMappable(
            norm=NORM,
            cmap=CMAP
        ),

        cax=cax,

        orientation="horizontal"

    )

    cb.set_ticks([
        0,
        20,
        40,
        60,
        80,
        100
    ])

    cb.ax.tick_params(
        labelsize=6.5,
        length=2.5,
        width=0.6
    )

    cb.set_label(
        "Frequency (%)",
        fontsize=7,
        labelpad=2
    )

    cb.outline.set_linewidth(0.6)


# ============================================================
# 21. PROGRAMA PRINCIPAL
# ============================================================

def main():

    parser = argparse.ArgumentParser(

        description=(
            "Genera la Figura 4 de fondos "
            "mutacionales de DENV3."
        )

    )

    parser.add_argument(
        "--excel",
        default=str(EXCEL_FILE)
    )

    parser.add_argument(
        "--sheet-a",
        default=SHEET_A
    )

    parser.add_argument(
        "--sheet-b",
        default=SHEET_B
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
    # LEER DATOS
    # ========================================================

    df_a = load_sheet(
        excel,
        args.sheet_a
    )

    df_b = load_sheet(
        excel,
        args.sheet_b
    )

    data_a = make_panel_a(df_a)
    data_b = make_panel_b(df_b)

    # ========================================================
    # MOSTRAR DATOS EN TERMINAL
    # ========================================================

    print("\n" + "=" * 70)
    print("PANEL A - 3III_B.3.2")
    print("=" * 70)

    print(
        df_a.to_string(index=False)
    )

    print("\n" + "=" * 70)
    print("PANEL B - 3III_C.2.1")
    print("=" * 70)

    print(
        df_b.to_string(index=False)
    )

    # ========================================================
    # CALCULAR ALTURAS PROPORCIONALES
    # ========================================================
    #
    # IMPORTANTE:
    #
    # Los paneles reciben espacio de acuerdo con la altura
    # real de sus tablas.
    #
    # Esto evita que el panel b comprima sus encabezados
    # y sus filas.
    #
    # ========================================================

    height_a = (
        HEADER_H
        + len(data_a["rows"]) * ROW_H_A
    )

    height_b = (
        HEADER_H
        + len(data_b["rows"]) * ROW_H_B
    )

    # ========================================================
    # CREAR FIGURA
    # ========================================================

    fig, axes = plt.subplots(

        2,
        1,

        figsize=FIGSIZE,

        gridspec_kw={

            "height_ratios": [
                height_a,
                height_b
            ],

            "hspace": PANEL_SPACE

        }

    )

    fig.subplots_adjust(

        left=FIG_LEFT,

        right=FIG_RIGHT,

        top=FIG_TOP,

        bottom=FIG_BOTTOM

    )

    draw_panel_a(
        axes[0],
        data_a
    )

    draw_panel_b(
        axes[1],
        data_b
    )

    draw_colorbar(fig)

    # ========================================================
    # EXPORTACIÓN
    # ========================================================

    stamp = datetime.now().strftime(
        "%Y%m%d_%H%M%S"
    )

    base = (
        outdir
        / f"Fig_dengue_4_v2_{stamp}"
    )

    png = base.with_suffix(".png")
    pdf = base.with_suffix(".pdf")

    # PNG - 600 DPI
    # PNG - 600 DPI - 16 x 11 CM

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

    # PDF vectorial opcional

    if EXPORT_PDF:

        fig.savefig(

            pdf,

            bbox_inches="tight",

            pad_inches=0.03,

            facecolor="white"

        )

    plt.close(fig)

    print("\n" + "=" * 70)
    print("ARCHIVOS GENERADOS")
    print("=" * 70)

    print(f"\nPNG (600 DPI):\n{png}")

    if EXPORT_PDF:

        print(f"\nPDF (vectorial):\n{pdf}")


if __name__ == "__main__":

    main()