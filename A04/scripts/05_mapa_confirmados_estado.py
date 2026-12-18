from pathlib import Path
import argparse

import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch


# ============================================================
# ARGUMENTOS
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Genera un mapa divulgativo de casos confirmados "
            "acumulados de dengue por entidad federativa."
        )
    )

    parser.add_argument(
        "--year",
        type=int,
        required=True,
        help="Año epidemiológico. Ejemplo: 2026"
    )

    parser.add_argument(
        "--week",
        type=int,
        required=True,
        help="Semana epidemiológica. Ejemplo: 36"
    )

    parser.add_argument(
        "--total",
        type=int,
        required=True,
        help="Total nacional de casos confirmados. Ejemplo: 5859"
    )

    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path("Data/epidemiologia"),
        help="Carpeta base de epidemiología."
    )

    return parser.parse_args()


# ============================================================
# DATOS DE CASOS CONFIRMADOS
# SEMANA EPIDEMIOLÓGICA 37 - 2026
# ============================================================

def cargar_datos():

    datos = {
        "ESTADO": [
            "SONORA",
            "TABASCO",
            "BAJA CALIFORNIA SUR",
            "SINALOA",
            "QUINTANA ROO",
            "AGUASCALIENTES",
            "VERACRUZ",
            "NAYARIT",
            "CHIAPAS",
            "CAMPECHE",
            "MICHOACÁN",
            "GUANAJUATO",
            "JALISCO",
            "YUCATÁN",
            "MORELOS",
            "TAMAULIPAS",
            "OAXACA",
            "SAN LUIS POTOSÍ",
            "GUERRERO",
            "PUEBLA",
            "HIDALGO",
            "MÉXICO",
            "COAHUILA",
            "DURANGO",
            "COLIMA",
            "NUEVO LEÓN",
            "BAJA CALIFORNIA",
            "QUERÉTARO",
            "CHIHUAHUA",
            "CIUDAD DE MÉXICO",
            "TLAXCALA",
            "ZACATECAS"
        ],

        "DNG": [
            574, 333, 84, 248, 200, 122, 539, 42,
            102, 23, 79, 85, 110, 23, 18, 32,
            20, 18, 8, 38, 17, 95, 5, 5,
            0, 7, 4, 0, 0, 0, 0, 0
        ],

        "DCSA": [
            673, 324, 143, 310, 102, 89, 467, 98,
            215, 24, 69, 48, 58, 21, 15, 23,
            35, 17, 23, 19, 7, 20, 12, 2,
            1, 8, 4, 0, 1, 0, 0, 0
        ],

        "DG": [
            23, 12, 16, 34, 8, 4, 27, 15,
            10, 1, 8, 5, 16, 1, 1, 2,
            6, 3, 0, 4, 0, 0, 1, 0,
            1, 1, 0, 1, 0, 0, 0, 0
        ]
    }

    df = pd.DataFrame(datos)

    # Total de casos confirmados por entidad
    df["TOTAL"] = df["DNG"] + df["DCSA"] + df["DG"]

    return df

def validar_estados(mapa, df):

    estados_datos = set(df["ESTADO"])
    estados_mapa = set(mapa["ESTADO"])

    # Estados presentes en los datos pero no en INEGI
    solo_datos = estados_datos - estados_mapa

    # Estados presentes en INEGI pero no en los datos
    solo_mapa = estados_mapa - estados_datos

    print()
    print("=" * 60)
    print("VALIDACIÓN DE ENTIDADES")
    print("=" * 60)

    print(f"Estados en datos: {len(estados_datos)}")
    print(f"Estados en mapa:  {len(estados_mapa)}")

    if not solo_datos and not solo_mapa:

        print()
        print("✓ Los 32 estados coinciden correctamente.")

    else:

        if solo_datos:
            print()
            print("Estados de los DATOS que no existen en el mapa:")
            for estado in sorted(solo_datos):
                print(f"  - {estado}")

        if solo_mapa:
            print()
            print("Estados del MAPA que no existen en los datos:")
            for estado in sorted(solo_mapa):
                print(f"  - {estado}")

        raise ValueError(
            "Los nombres de las entidades no coinciden."
        )

    print()
# ============================================================
# NORMALIZAR NOMBRES
# ============================================================

def normalizar_nombre(nombre):

    nombre = str(nombre).upper().strip()

    reemplazos = {
        "ESTADO DE MÉXICO": "MÉXICO",
        "MEXICO": "MÉXICO",
        "MICHOACAN": "MICHOACÁN",
        "MICHOACÁN DE OCAMPO": "MICHOACÁN",
        "VERACRUZ DE IGNACIO DE LA LLAVE": "VERACRUZ",
        "SAN LUIS POTOSI": "SAN LUIS POTOSÍ",
        "NUEVO LEON": "NUEVO LEÓN",
        "QUERETARO": "QUERÉTARO",
        "QUERÉTARO DE ARTEAGA": "QUERÉTARO",
        "YUCATAN": "YUCATÁN",
        "CIUDAD DE MEXICO": "CIUDAD DE MÉXICO",
        "DISTRITO FEDERAL": "CIUDAD DE MÉXICO",
        "COAHUILA DE ZARAGOZA": "COAHUILA"
    }

    return reemplazos.get(
        nombre,
        nombre
    )


# ============================================================
# CARGAR MAPA
# ============================================================
def cargar_mapa(data_dir):

    archivo = (
        data_dir
        / "geografia"
        / "mexico_estados.geojson"
    )

    if not archivo.exists():
        raise FileNotFoundError(
            f"No existe el archivo geográfico:\n{archivo}"
        )

    mapa = gpd.read_file(archivo)

    # --------------------------------------------------------
    # COMPROBAR QUE TENEMOS LAS 32 ENTIDADES
    # --------------------------------------------------------

    if len(mapa) != 32:
        print(
            f"[ADVERTENCIA] El mapa contiene "
            f"{len(mapa)} entidades, no 32."
        )

    # --------------------------------------------------------
    # NOMBRE DE LA ENTIDAD
    # --------------------------------------------------------

    mapa["ESTADO"] = (
        mapa["nomgeo"]
        .apply(normalizar_nombre)
    )

    print()
    print("=" * 60)
    print("MAPA DE MÉXICO CARGADO")
    print("=" * 60)
    print(f"Entidades: {len(mapa)}")
    print()

    print(
        mapa[
            ["cve_ent", "nomgeo", "ESTADO"]
        ].to_string(index=False)
    )

    print()

    return mapa
# ============================================================
# UNIR MAPA + DATOS
# ============================================================

def unir_datos(mapa, df):

    mapa = mapa.merge(
        df,
        on="ESTADO",
        how="left",
        validate="one_to_one"
    )

    # --------------------------------------------------------
    # COMPROBAR QUE NINGÚN ESTADO QUEDÓ SIN DATOS
    # --------------------------------------------------------

    faltantes = mapa[
        mapa["TOTAL"].isna()
    ]

    if not faltantes.empty:

        print()
        print("[ERROR] Estados sin datos después del merge:")

        print(
            faltantes[
                ["cve_ent", "nomgeo", "ESTADO"]
            ].to_string(index=False)
        )

        raise ValueError(
            "Hay entidades sin datos. "
            "No se generará el mapa."
        )

    # --------------------------------------------------------
    # MOSTRAR EXACTAMENTE QUÉ SE VA A PINTAR
    # --------------------------------------------------------

    print()
    print("=" * 75)
    print("DATOS ASIGNADOS A CADA ENTIDAD DEL MAPA")
    print("=" * 75)

    print(
        mapa[
            [
                "cve_ent",
                "nomgeo",
                "DNG",
                "DCSA",
                "DG",
                "TOTAL"
            ]
        ]
        .sort_values("cve_ent")
        .to_string(index=False)
    )

    print()

    return mapa

# ============================================================
# CREAR MAPA
# ============================================================

def crear_mapa(
    mapa,
    df,
    year,
    week,
    data_dir
):

    # --------------------------------------------------------
    # PALETA
    # --------------------------------------------------------

    colores = [
        "#E8E2D3",   # 0
        "#F8D98A",   # 1 - 25
        "#F6B84A",   # 26 - 100
        "#F28C28",   # 101 - 250
        "#E45B2A",   # 251 - 500
        "#C83E32",   # 501 - 1000
        "#8E1838"    # > 1000
    ]

    cmap = ListedColormap(
        colores
    )

    # --------------------------------------------------------
    # INTERVALOS
    # --------------------------------------------------------
    #
    # Los límites están definidos para:
    #
    # 0
    # 1-25
    # 26-100
    # 101-250
    # 251-500
    # 501-1000
    # >1000
    #
    # El -0.5 permite que exactamente 0 tenga su propia clase.
    # --------------------------------------------------------

    limites = [
        -0.5,
        0.5,
        25.5,
        100.5,
        250.5,
        500.5,
        1000.5,
        float("inf")
    ]

    norm = BoundaryNorm(
        limites,
        cmap.N
    )

    # --------------------------------------------------------
    # FIGURA
    # --------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(13.5, 7)
    )

    color_fondo = "#FFF9ED"
    color_texto = "#0B5147"

    fig.patch.set_facecolor(
        color_fondo
    )

    ax.set_facecolor(
        color_fondo
    )

    # --------------------------------------------------------
    # DIBUJAR ESTADOS
    # --------------------------------------------------------

    mapa.plot(
        column="TOTAL",
        cmap=cmap,
        norm=norm,
        linewidth=0.8,
        edgecolor="white",
        ax=ax
    )

    # --------------------------------------------------------
    # BORDE EXTERIOR SUAVE
    # --------------------------------------------------------

    mapa.boundary.plot(
        ax=ax,
        linewidth=0.35,
        color="#D8CFC0"
    )

    # --------------------------------------------------------
    # LEYENDA
    # --------------------------------------------------------

    etiquetas = [
        "0",
        "1 – 25",
        "26 – 100",
        "101 – 250",
        "251 – 500",
        "501 – 1,000",
        "> 1,000"
    ]

    elementos_leyenda = [
        Patch(
            facecolor=color,
            edgecolor="none",
            label=etiqueta
        )
        for color, etiqueta
        in zip(
            colores,
            etiquetas
        )
    ]

    leyenda = ax.legend(
        handles=elementos_leyenda,
        title="Casos confirmados",
        loc="center left",
        bbox_to_anchor=(1.02, 0.50),
        frameon=False,
        fontsize=13,
        title_fontsize=14,
        borderaxespad=0
    )

    plt.setp(
        leyenda.get_title(),
        fontweight="bold",
        color=color_texto
    )

    for texto in leyenda.get_texts():
        texto.set_color(
            color_texto
        )

    # --------------------------------------------------------
    # TÍTULO
    # --------------------------------------------------------

    total_nacional = int(
        df["TOTAL"].sum()
    )

    ax.set_title(
        (
            "Casos confirmados acumulados de dengue\n"
            f"por entidad federativa, {year}"
        ),
        fontsize=21,
        fontweight="bold",
        color=color_texto,
        pad=18
    )

    # --------------------------------------------------------
    # SUBTÍTULO
    # --------------------------------------------------------

    ax.text(
        0.5,
        1.00,
        (
            f"Semana epidemiológica {week}  •  "
            f"{total_nacional:,} casos confirmados"
        ),
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=14,
        color=color_texto
    )

    # --------------------------------------------------------
    # QUITAR EJES
    # --------------------------------------------------------

    ax.set_axis_off()
    # RESERVAR ESPACIO A LA DERECHA PARA LA LEYENDA
    # --------------------------------------------------------

    fig.subplots_adjust(
        right=0.78
    )
    # --------------------------------------------------------
    # AJUSTAR
    # --------------------------------------------------------
    # --------------------------------------------------------


    plt.tight_layout()

    # --------------------------------------------------------
    # SALIDA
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
        / (
            f"mapa_confirmados_dengue_"
            f"{year}_SE{week:02d}.png"
        )
    )

    archivo_pdf = (
        carpeta_salida
        / (
            f"mapa_confirmados_dengue_"
            f"{year}_SE{week:02d}.pdf"
        )
    )

    fig.savefig(
        archivo_png,
        dpi=300,
        bbox_inches="tight",
        facecolor=fig.get_facecolor()
    )

    fig.savefig(
        archivo_pdf,
        bbox_inches="tight",
        facecolor=fig.get_facecolor()
    )

    print()
    print("=" * 60)
    print("MAPA GENERADO")
    print("=" * 60)
    print(
        f"Total nacional: "
        f"{total_nacional:,}"
    )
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

    # ========================================================
    # CARGAR DATOS EPIDEMIOLÓGICOS
    # ========================================================

    df = cargar_datos()

    # Normalizar nombres
    df["ESTADO"] = (
        df["ESTADO"]
        .apply(normalizar_nombre)
    )

    # ========================================================
    # MOSTRAR CASOS
    # ========================================================

    print()
    print("=" * 60)
    print("CASOS POR ENTIDAD")
    print("=" * 60)

    print(
        df[
            [
                "ESTADO",
                "DNG",
                "DCSA",
                "DG",
                "TOTAL"
            ]
        ]
        .sort_values(
            "TOTAL",
            ascending=False
        )
        .to_string(index=False)
    )

    print()

    total_nacional = df["TOTAL"].sum()

    print(
        "TOTAL NACIONAL:",
        f"{total_nacional:,}"
    )

    # ========================================================
    # COMPROBAR TOTAL NACIONAL
    # ========================================================

    if total_nacional != args.total:

        raise ValueError(
            f"El total nacional debería ser , "
            f"pero se obtuvieron {total_nacional:,}."
        )

    print("✓ Total nacional correcto: 5,450")

    # ========================================================
    # CARGAR MAPA INEGI
    # ========================================================

    mapa = cargar_mapa(
        args.data_dir
    )

    # ========================================================
    # VALIDAR ENTIDADES
    # ========================================================

    validar_estados(
        mapa,
        df
    )

    # ========================================================
    # UNIR MAPA + DATOS
    # ========================================================

    mapa = unir_datos(
        mapa,
        df
    )

    # ========================================================
    # GENERAR MAPA
    # ========================================================

    crear_mapa(
        mapa=mapa,
        df=df,
        year=args.year,
        week=args.week,
        data_dir=args.data_dir
    )


if __name__ == "__main__":
    main()