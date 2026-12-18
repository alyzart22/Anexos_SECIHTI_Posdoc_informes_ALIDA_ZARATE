from pathlib import Path
import argparse

import pandas as pd
import matplotlib.pyplot as plt
#04_grafica_confirmados_divulgacion


# ============================================================
# ARGUMENTOS
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Genera una gráfica divulgativa de la tendencia "
            "semanal de casos confirmados de dengue."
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

def cargar_datos(year, data_dir):

    archivo = (
        data_dir
        / "resultados"
        / f"dengue_mexico_{year}_semanal.csv"
    )

    if not archivo.exists():
        raise FileNotFoundError(
            f"No existe el archivo: {archivo}"
        )

    df = pd.read_csv(archivo)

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
# REVISAR DATOS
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
            df.loc[
                negativos,
                [
                    "SEMANA",
                    *columnas
                ]
            ].to_string(index=False)
        )

        print()


# ============================================================
# GRÁFICA DIVULGATIVA
# ============================================================

def crear_grafica(df, year, data_dir):

    # --------------------------------------------------------
    # COLORES
    # --------------------------------------------------------

    color_dng = "#F6C453"
    color_dcsa = "#F28C28"
    color_dg = "#C94C4C"

    color_texto = "#0B5147"
    color_grid = "#B8C8C2"

    # --------------------------------------------------------
    # DATOS
    # --------------------------------------------------------

    semanas = df["SEMANA"]

    dng = df["DNG_SEMANA"]
    dcsa = df["DCSA_SEMANA"]
    dg = df["DG_SEMANA"]

    # --------------------------------------------------------
    # FIGURA
    #
    # Más compacta que la gráfica anterior para poder
    # incorporarla a la infografía.
    # --------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(11, 6)
    )

    # Fondo claro
    fig.patch.set_facecolor("#FFF9ED")
    ax.set_facecolor("#FFF9ED")

    # --------------------------------------------------------
    # BARRAS APILADAS
    #
    # width=1.0 hace que las barras estén pegadas.
    # --------------------------------------------------------

    ancho_barra = 0.90

    ax.bar(semanas,dng,width=ancho_barra,label="Dengue no grave",color=color_dng,linewidth=0)

    ax.bar(semanas,dcsa, bottom=dng,width=ancho_barra,label="Dengue con signos de alarma",color=color_dcsa,linewidth=0)

    ax.bar(semanas,dg,bottom=dng + dcsa,width=ancho_barra,label="Dengue grave",color=color_dg,linewidth=0)
    # ========================================================
    # EJE X: MESES
    # ========================================================
    #
    # Las barras siguen siendo SEMANALES.
    #
    # Los meses únicamente sustituyen visualmente a los
    # números 1-36 del eje X.
    #
    # Las posiciones se colocan aproximadamente en el centro
    # del grupo de semanas correspondiente a cada mes.
    # ========================================================

    meses = [
        "Enero",
        "Febrero",
        "Marzo",
        "Abril",
        "Mayo",
        "Junio",
        "Julio",
        "Agosto",
        "Septiembre"
    ]

    posiciones_meses = [
        2.5,
        6.5,
        10.5,
        15.0,
        19.0,
        23.5,
        28.0,
        32.0,
        35.0
    ]

    ax.set_xticks(
        posiciones_meses
    )

    ax.set_xticklabels( meses, rotation=45, ha="right",fontsize=18,fontweight="bold",color=color_texto )

    ax.tick_params(axis="x", length=0, pad=8)

    # --------------------------------------------------------
    # EJE Y
    # --------------------------------------------------------

    maximo = (
        df["TOTAL_CONFIRMADOS_SEMANA"]
        .max()
    )

    # Para 2026 llegará a 400.
    # Si otro año tiene más casos, aumenta automáticamente.
    limite_y = (
        int(maximo / 100) + 1
    ) * 100

    ax.set_ylim(
        0,
        limite_y
    )

    ticks_y = range(
        0,
        limite_y + 1,
        100
    )

    ax.set_yticks(
        ticks_y
    )

    ax.tick_params(
        axis="y",
        labelsize=18,
        length=0,
        colors=color_texto,
        pad=8
    )

    # Poner números del eje Y en negritas
    for etiqueta in ax.get_yticklabels():
        etiqueta.set_fontweight("bold")

    # --------------------------------------------------------
    # ETIQUETA EJE Y
    # --------------------------------------------------------

    ax.set_ylabel(
        "Casos confirmados",
        fontsize=19,
        fontweight="bold",
        color=color_texto,
        labelpad=14
    )

    # No necesitamos "Semana epidemiológica" debajo porque
    # visualmente estamos mostrando los meses.
    ax.set_xlabel("")

    # --------------------------------------------------------
    # SIN NÚMEROS SOBRE LAS BARRAS
    # --------------------------------------------------------
    #
    # Deliberadamente no usamos ax.text().
    # La tendencia queda mucho más limpia para divulgación.
    # --------------------------------------------------------

    # --------------------------------------------------------
    # LÍNEAS HORIZONTALES
    # --------------------------------------------------------

    ax.grid(
        axis="y",
        linestyle="--",
        linewidth=0.8,
        alpha=0.45,
        color=color_grid
    )

    ax.set_axisbelow(True)

    # --------------------------------------------------------
    # EJES
    # --------------------------------------------------------

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.spines["left"].set_color(
        color_texto
    )

    ax.spines["bottom"].set_color(
        color_texto
    )

    ax.spines["left"].set_linewidth(
        1.8
    )

    ax.spines["bottom"].set_linewidth(
        1.8
    )

    # --------------------------------------------------------
    # QUITAR ESPACIO LATERAL
    # --------------------------------------------------------

    ax.set_xlim(
        semanas.min() - 0.5,
        semanas.max() + 0.5
    )

    ax.margins(
        x=0
    )

    # --------------------------------------------------------
    # LEYENDA
    # --------------------------------------------------------

    ax.legend(
        frameon=False,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.10),
        fontsize=13
    )

    # --------------------------------------------------------
    # AJUSTAR
    # --------------------------------------------------------

    plt.tight_layout()

    # --------------------------------------------------------
    # GUARDAR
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
        / f"confirmados_dengue_{year}_divulgacion.png"
    )

    archivo_pdf = (
        carpeta_salida
        / f"confirmados_dengue_{year}_divulgacion.pdf"
    )

    # PNG normal
    fig.savefig(
        archivo_png,
        dpi=300,
        bbox_inches="tight",
        facecolor=fig.get_facecolor()
    )

    # PDF vectorial
    fig.savefig(
        archivo_pdf,
        bbox_inches="tight",
        facecolor=fig.get_facecolor()
    )

    print()
    print("=" * 60)
    print("GRÁFICA DIVULGATIVA GENERADA")
    print("=" * 60)
    print(f"PNG: {archivo_png}")
    print(f"PDF: {archivo_pdf}")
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

    revisar_datos(df)

    crear_grafica(
        df=df,
        year=args.year,
        data_dir=args.data_dir
    )


if __name__ == "__main__":
    main()