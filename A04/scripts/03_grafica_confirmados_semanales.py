from pathlib import Path
import argparse

import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# ARGUMENTOS
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Genera una gráfica divulgativa de casos "
            "confirmados de dengue por semana epidemiológica."
        )
    )

    parser.add_argument(
        "--year",
        type=int,
        required=True,
        help="Año epidemiológico. Ejemplo: 2026"
    )

    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path("Data/epidemiologia"),
        help="Carpeta base de epidemiología."
    )

    return parser.parse_args()


# ============================================================
# CARGAR DATOS
# ============================================================

def cargar_datos(
    year,
    data_dir
):

    archivo = (
        data_dir
        / "resultados"
        / f"dengue_mexico_{year}_semanal.csv"
    )

    if not archivo.exists():

        raise FileNotFoundError(
            f"No existe el archivo: {archivo}"
        )

    df = pd.read_csv(
        archivo
    )

    columnas_necesarias = [
        "SEMANA",
        "DNG_SEMANA",
        "DCSA_SEMANA",
        "DG_SEMANA",
        "TOTAL_CONFIRMADOS_SEMANA"
    ]

    faltantes = [
        columna
        for columna in columnas_necesarias
        if columna not in df.columns
    ]

    if faltantes:

        raise ValueError(
            "Faltan columnas necesarias: "
            f"{faltantes}"
        )

    df = (
        df
        .sort_values("SEMANA")
        .reset_index(drop=True)
    )

    return df


# ============================================================
# REVISAR INCREMENTOS
# ============================================================

def revisar_datos(df):

    columnas = [
        "DNG_SEMANA",
        "DCSA_SEMANA",
        "DG_SEMANA",
        "TOTAL_CONFIRMADOS_SEMANA"
    ]

    negativos = (
        df[columnas] < 0
    ).any(axis=1)

    if negativos.any():

        print()
        print(
            "[ADVERTENCIA] Existen incrementos negativos."
        )

        print(
            "Esto puede indicar correcciones retrospectivas "
            "en los reportes."
        )

        print()

        print(
            df.loc[
                negativos,
                [
                    "SEMANA",
                    *columnas
                ]
            ].to_string(
                index=False
            )
        )

        print()


# ============================================================
# GRÁFICA
# ============================================================

def crear_grafica(
    df,
    year,
    data_dir
):

    # --------------------------------------------------------
    # COLORES
    # --------------------------------------------------------

    color_dng = "#F6C453"
    color_dcsa = "#F28C28"
    color_dg = "#C94C4C"

    # --------------------------------------------------------
    # FIGURA
    # --------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(15, 7)
    )

    semanas = df[
        "SEMANA"
    ]

    dng = df[
        "DNG_SEMANA"
    ]

    dcsa = df[
        "DCSA_SEMANA"
    ]

    dg = df[
        "DG_SEMANA"
    ]

    total = df[
        "TOTAL_CONFIRMADOS_SEMANA"
    ]

    # --------------------------------------------------------
    # BARRAS APILADAS
    # --------------------------------------------------------

    ax.bar(
        semanas,
        dng,
        label="Dengue no grave (DNG)",
        color=color_dng,
        width=0.78
    )

    ax.bar(
        semanas,
        dcsa,
        bottom=dng,
        label="Dengue con signos de alarma (DCSA)",
        color=color_dcsa,
        width=0.78
    )

    ax.bar(
        semanas,
        dg,
        bottom=dng + dcsa,
        label="Dengue grave (DG)",
        color=color_dg,
        width=0.78
    )

    # --------------------------------------------------------
    # TÍTULO
    # --------------------------------------------------------

    ax.set_title(
        (
            "Casos confirmados de dengue "
            "por semana epidemiológica\n"
            f"México, {year}"
        ),
        fontsize=20,
        fontweight="bold",
        loc="left",
        pad=20
    )

    # --------------------------------------------------------
    # EJES
    # --------------------------------------------------------

    ax.set_xlabel(
        f"Semana epidemiológica\n{year}",
        fontsize=12,
        fontweight="bold"
    )

    ax.set_ylabel(
        "Casos confirmados",
        fontsize=12,
        fontweight="bold"
    )

    # --------------------------------------------------------
    # SEMANAS
    # --------------------------------------------------------

    ax.set_xticks(
        semanas
    )

    ax.set_xticklabels(
        semanas.astype(int),
        fontsize=9
    )

    # --------------------------------------------------------
    # TOTAL SOBRE CADA BARRA
    # --------------------------------------------------------

    for semana, valor in zip(
        semanas,
        total
    ):

        if pd.isna(valor):
            continue

        ax.text(
            semana,
            valor + 4,
            f"{int(valor)}",
            ha="center",
            va="bottom",
            fontsize=7,
            fontweight="bold"
        )

    # --------------------------------------------------------
    # LEYENDA
    # --------------------------------------------------------

    ax.legend(
        frameon=False,
        ncol=3,
        loc="upper left",
        bbox_to_anchor=(0, 1.01)
    )

    # --------------------------------------------------------
    # ESTILO DIVULGATIVO
    # --------------------------------------------------------

    ax.spines[
        "top"
    ].set_visible(False)

    ax.spines[
        "right"
    ].set_visible(False)

    ax.spines[
        "left"
    ].set_visible(False)

    ax.grid(
        axis="y",
        alpha=0.20
    )

    ax.set_axisbelow(
        True
    )

    ax.tick_params(
        axis="y",
        length=0
    )

    ax.margins(
        x=0.01
    )

    # --------------------------------------------------------
    # NOTA METODOLÓGICA
    # --------------------------------------------------------

    fig.text(
        0.125,
        0.015,
        (
            "Nota: los casos semanales corresponden a la "
            "diferencia entre los acumulados reportados "
            "en cortes epidemiológicos consecutivos."
        ),
        fontsize=9
    )

    # --------------------------------------------------------
    # AJUSTAR
    # --------------------------------------------------------

    plt.tight_layout(
        rect=[
            0,
            0.07,
            1,
            1
        ]
    )

    # --------------------------------------------------------
    # GUARDAR
    # --------------------------------------------------------
    #
    # Las imágenes quedan directamente en:
    #
    # Data/epidemiologia/resultados/
    #
    # junto con el CSV.
    # --------------------------------------------------------

    carpeta_salida = (
        data_dir
        / "resultados"
    )

    carpeta_salida.mkdir(
        parents=True,
        exist_ok=True
    )

    archivo_png = (
        carpeta_salida
        / f"confirmados_dengue_{year}_semanal.png"
    )

    archivo_pdf = (
        carpeta_salida
        / f"confirmados_dengue_{year}_semanal.pdf"
    )

    fig.savefig(
        archivo_png,
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        archivo_pdf,
        bbox_inches="tight"
    )

    # --------------------------------------------------------
    # MOSTRAR RESULTADOS
    # --------------------------------------------------------

    print()
    print("=" * 60)
    print("GRÁFICA GENERADA")
    print("=" * 60)

    print(
        f"PNG: {archivo_png}"
    )

    print(
        f"PDF: {archivo_pdf}"
    )

    print()

    plt.show()


# ============================================================
# MAIN
# ============================================================

def main():

    args = parse_args()

    df = cargar_datos(
        year=args.year,
        data_dir=args.data_dir
    )

    revisar_datos(
        df
    )

    crear_grafica(
        df=df,
        year=args.year,
        data_dir=args.data_dir
    )


if __name__ == "__main__":
    main()