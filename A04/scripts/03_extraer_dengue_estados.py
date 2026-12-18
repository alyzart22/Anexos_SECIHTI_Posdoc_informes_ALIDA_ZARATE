#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Extrae los casos acumulados de dengue por entidad federativa
a partir de los boletines epidemiológicos semanales en PDF.

Uso:
    python Code/graficas/03_extraer_dengue_estados.py --year 2025

Entrada:
    Data/epidemiologia/<YEAR>/Semana_XX.pdf

Salida:
    Data/epidemiologia/resultados/
        dengue_mexico_<YEAR>_estados_semanal.csv

El archivo de salida contiene una fila por:
    AÑO × SEMANA × ESTADO

Además calcula los casos nuevos de cada semana a partir
de las diferencias entre acumulados consecutivos.
"""

import argparse
import re
import unicodedata
from pathlib import Path

import pandas as pd
import pdfplumber


# ============================================================
# CONFIGURACIÓN
# ============================================================

ESTADOS_CANONICOS = [
    "AGUASCALIENTES",
    "BAJA CALIFORNIA",
    "BAJA CALIFORNIA SUR",
    "CAMPECHE",
    "CHIAPAS",
    "CHIHUAHUA",
    "COAHUILA",
    "COLIMA",
    "CIUDAD DE MEXICO",
    "DURANGO",
    "GUANAJUATO",
    "GUERRERO",
    "HIDALGO",
    "JALISCO",
    "MEXICO",
    "MICHOACAN",
    "MORELOS",
    "NAYARIT",
    "NUEVO LEON",
    "OAXACA",
    "PUEBLA",
    "QUERETARO",
    "QUINTANA ROO",
    "SAN LUIS POTOSI",
    "SINALOA",
    "SONORA",
    "TABASCO",
    "TAMAULIPAS",
    "TLAXCALA",
    "VERACRUZ",
    "YUCATAN",
    "ZACATECAS",
]


# Variantes que aparecen en los PDFs
ALIAS_ESTADOS = {
    "CD MEXICO": "CIUDAD DE MEXICO",
    "CIUDAD DE MEXICO": "CIUDAD DE MEXICO",
    "MEXICO": "MEXICO",
}


# ============================================================
# FUNCIONES AUXILIARES
# ============================================================

def quitar_acentos(texto):
    """Convierte MICHOACÁN -> MICHOACAN, etc."""
    return "".join(
        c
        for c in unicodedata.normalize("NFD", texto)
        if unicodedata.category(c) != "Mn"
    )


def normalizar_texto(texto):
    texto = quitar_acentos(str(texto))
    texto = texto.upper()
    texto = re.sub(r"\s+", " ", texto)
    return texto.strip()


def normalizar_estado(estado):
    estado = normalizar_texto(estado)

    if estado in ALIAS_ESTADOS:
        return ALIAS_ESTADOS[estado]

    return estado


def numero_entero(valor):
    """
    Convierte:
        '1,158' -> 1158
        '908'   -> 908
    """
    valor = str(valor).replace(",", "").strip()
    return int(valor)


def numero_decimal(valor):
    """
    Convierte valores de incidencia a float.
    """
    valor = str(valor).replace(",", "").strip()
    return float(valor)


def obtener_semana(nombre_archivo):
    """
    Obtiene el número de semana desde:
        Semana_01.pdf
        Semana_10.pdf
        Semana_53.pdf
    """
    match = re.search(
        r"Semana[_\-\s]*(\d+)",
        nombre_archivo,
        re.IGNORECASE,
    )

    if not match:
        raise ValueError(
            f"No se pudo obtener la semana de {nombre_archivo}"
        )

    return int(match.group(1))

def datos_fijos_semana_52_2025():
    """
    Fallback para Semana 52 de 2025.

    En este PDF la tabla estatal existe en la página 6,
    pero la codificación interna del PDF hace que
    pdfplumber.extract_text() descomponga las filas.

    Los valores corresponden directamente a la tabla:
    "Casos e Incidencia de Dengue por Entidad Federativa;
    México, 2025", Semana 52.

    Fuente dentro del PDF:
    Semana_52.pdf, página 6.
    """

    datos = [
        # ESTADO, DNG, DCSA, DG, TOTAL,
        # INC_DNG, INC_DCSA, INC_DG, INC_TOTAL

        ("SONORA", 2514, 1781, 103, 4398, 77.34, 54.79, 3.17, 135.30),
        ("BAJA CALIFORNIA SUR", 319, 320, 38, 677, 36.09, 36.20, 4.30, 76.59),
        ("SINALOA", 886, 1076, 89, 2051, 27.06, 32.86, 2.72, 62.64),
        ("NAYARIT", 178, 311, 28, 517, 12.96, 22.65, 2.04, 37.65),
        ("VERACRUZ", 1423, 1351, 89, 2863, 16.25, 15.43, 1.02, 32.70),
        ("TABASCO", 445, 345, 28, 818, 16.45, 12.76, 1.04, 30.25),
        ("JALISCO", 1297, 926, 94, 2317, 14.76, 10.54, 1.07, 26.36),
        ("MICHOACAN", 642, 613, 35, 1290, 12.90, 12.32, 0.70, 25.92),
        ("GUANAJUATO", 775, 768, 54, 1597, 11.98, 11.87, 0.83, 24.68),
        ("SAN LUIS POTOSI", 387, 215, 29, 631, 13.08, 7.27, 0.98, 21.33),
        ("COAHUILA", 372, 325, 24, 721, 10.86, 9.49, 0.70, 21.05),
        ("TAMAULIPAS", 405, 192, 17, 614, 10.69, 5.07, 0.45, 16.20),
        ("QUINTANA ROO", 134, 136, 10, 280, 7.02, 7.13, 0.52, 14.68),
        ("GUERRERO", 147, 340, 24, 511, 3.97, 9.17, 0.65, 13.79),
        ("CHIAPAS", 255, 482, 41, 778, 4.16, 7.86, 0.67, 12.69),
        ("HIDALGO", 228, 66, 1, 295, 7.01, 2.03, 0.03, 9.07),
        ("YUCATAN", 82, 107, 9, 198, 3.45, 4.50, 0.38, 8.32),
        ("MORELOS", 55, 85, 9, 149, 2.57, 3.97, 0.42, 6.95),
        ("OAXACA", 45, 202, 28, 275, 1.06, 4.76, 0.66, 6.48),
        ("PUEBLA", 295, 115, 6, 416, 4.28, 1.67, 0.09, 6.04),
        ("COLIMA", 18, 27, 4, 49, 2.13, 3.20, 0.47, 5.81),
        ("CAMPECHE", 21, 23, 2, 46, 1.94, 2.13, 0.19, 4.26),
        ("QUERETARO", 69, 30, 1, 100, 2.79, 1.21, 0.04, 4.04),
        ("AGUASCALIENTES", 30, 30, 1, 61, 1.97, 1.97, 0.07, 4.00),
        ("NUEVO LEON", 39, 55, 8, 102, 0.65, 0.92, 0.13, 1.71),
        ("MEXICO", 103, 70, 8, 181, 0.56, 0.38, 0.04, 0.99),
        ("BAJA CALIFORNIA", 14, 17, 0, 31, 0.36, 0.44, 0.00, 0.79),
        ("DURANGO", 4, 5, 0, 9, 0.21, 0.26, 0.00, 0.46),
        ("CHIHUAHUA", 1, 2, 2, 5, 0.03, 0.05, 0.05, 0.13),
        ("ZACATECAS", 1, 0, 0, 1, 0.06, 0.00, 0.00, 0.06),
        ("CIUDAD DE MEXICO", 0, 0, 0, 0, 0.00, 0.00, 0.00, 0.00),
        ("TLAXCALA", 0, 0, 0, 0, 0.00, 0.00, 0.00, 0.00),
    ]

    filas = []

    for (
        estado,
        dng,
        dcsa,
        dg,
        total,
        incidencia_dng,
        incidencia_dcsa,
        incidencia_dg,
        incidencia_total,
    ) in datos:

        filas.append(
            {
                "ESTADO": estado,
                "DNG": dng,
                "DCSA": dcsa,
                "DG": dg,
                "TOTAL_CONFIRMADOS": total,
                "INCIDENCIA_DNG": incidencia_dng,
                "INCIDENCIA_DCSA": incidencia_dcsa,
                "INCIDENCIA_DG": incidencia_dg,
                "INCIDENCIA_TOTAL": incidencia_total,
            }
        )

    df = pd.DataFrame(filas)

    total_pdf = {
        "DNG": 11184,
        "DCSA": 10015,
        "DG": 782,
        "TOTAL_CONFIRMADOS": 21981,
    }

    return df, total_pdf

# ============================================================
# LOCALIZAR TABLA ESTATAL
# ============================================================

def localizar_tabla_estatal(pdf):
    """
    Busca la página que contiene la tabla:

        CONFIRMADOS ACUMULADOS
        TASA DE INCIDENCIA
        ESTADO
        DNG DCSA DG TOTAL ...

    No exige el título largo porque, por ejemplo,
    Semana 01 de 2025 no lo contiene.
    """

    for numero, pagina in enumerate(pdf.pages, start=1):

        texto = pagina.extract_text() or ""
        t = normalizar_texto(texto)

        tiene_columnas = (
            "CONFIRMADOS ACUMULADOS" in t
            and "TASA DE INCIDENCIA" in t
            and "ESTADO" in t
            and "DNG" in t
            and "DCSA" in t
            and "DG" in t
            and "TOTAL" in t
        )

        # Contamos cuántas entidades aparecen.
        # Esto ayuda a evitar confundir esta tabla con otras.
        estados_presentes = sum(
            1
            for estado in ESTADOS_CANONICOS
            if estado in t
        )

        if tiene_columnas and estados_presentes >= 20:
            return numero, pagina, texto

    raise ValueError(
        "No se encontró una tabla estatal con "
        "CONFIRMADOS ACUMULADOS, TASA DE INCIDENCIA "
        "y suficientes entidades federativas."
    )


# ============================================================
# EXTRAER FILAS
# ============================================================

def extraer_tabla_estatal(texto):
    """
    Extrae líneas como:

    SINALOA 45 113 13 171 1.37 3.45 0.40 5.22

    Devuelve:
        dataframe de estados
        totales publicados en el PDF
    """

    filas = []

    total_pdf = None

    for linea in texto.splitlines():

        linea = linea.strip()

        if not linea:
            continue

        linea_normalizada = normalizar_texto(linea)

        # ----------------------------------------------------
        # TOTAL
        # ----------------------------------------------------

        patron_total = re.match(
            r"^TOTAL\s+"
            r"([\d,]+)\s+"
            r"([\d,]+)\s+"
            r"([\d,]+)\s+"
            r"([\d,]+)\s+"
            r"([\d.,]+)\s+"
            r"([\d.,]+)\s+"
            r"([\d.,]+)\s+"
            r"([\d.,]+)$",
            linea_normalizada,
        )

        if patron_total:

            total_pdf = {
                "DNG": numero_entero(
                    patron_total.group(1)
                ),
                "DCSA": numero_entero(
                    patron_total.group(2)
                ),
                "DG": numero_entero(
                    patron_total.group(3)
                ),
                "TOTAL_CONFIRMADOS": numero_entero(
                    patron_total.group(4)
                ),
            }

            continue

        # ----------------------------------------------------
        # ESTADOS
        # ----------------------------------------------------

        patron = re.match(
            r"^(.+?)\s+"
            r"([\d,]+)\s+"
            r"([\d,]+)\s+"
            r"([\d,]+)\s+"
            r"([\d,]+)\s+"
            r"([\d.,]+)\s+"
            r"([\d.,]+)\s+"
            r"([\d.,]+)\s+"
            r"([\d.,]+)$",
            linea_normalizada,
        )

        if not patron:
            continue

        estado = normalizar_estado(
            patron.group(1)
        )

        if estado not in ESTADOS_CANONICOS:
            continue

        dng = numero_entero(
            patron.group(2)
        )

        dcsa = numero_entero(
            patron.group(3)
        )

        dg = numero_entero(
            patron.group(4)
        )

        total = numero_entero(
            patron.group(5)
        )

        incidencia_dng = numero_decimal(
            patron.group(6)
        )

        incidencia_dcsa = numero_decimal(
            patron.group(7)
        )

        incidencia_dg = numero_decimal(
            patron.group(8)
        )

        incidencia_total = numero_decimal(
            patron.group(9)
        )

        filas.append(
            {
                "ESTADO": estado,
                "DNG": dng,
                "DCSA": dcsa,
                "DG": dg,
                "TOTAL_CONFIRMADOS": total,
                "INCIDENCIA_DNG": incidencia_dng,
                "INCIDENCIA_DCSA": incidencia_dcsa,
                "INCIDENCIA_DG": incidencia_dg,
                "INCIDENCIA_TOTAL": incidencia_total,
            }
        )

    if not filas:
        raise ValueError(
            "Se encontró la página estatal, "
            "pero no fue posible extraer sus filas."
        )

    df = pd.DataFrame(filas)

    return df, total_pdf


# ============================================================
# VALIDACIÓN DE UNA SEMANA
# ============================================================

def validar_semana(
    df,
    total_pdf,
    semana,
    nacional=None,
):
    """
    Valida:
      1. 32 estados.
      2. Sin duplicados.
      3. DNG + DCSA + DG = TOTAL por estado.
      4. Suma estatal = TOTAL publicado en PDF.
      5. Suma estatal = CSV nacional, si existe.
    """

    # --------------------------------------------------------
    # 32 estados
    # --------------------------------------------------------

    if len(df) != 32:

        encontrados = set(df["ESTADO"])
        esperados = set(ESTADOS_CANONICOS)

        faltantes = sorted(
            esperados - encontrados
        )

        extras = sorted(
            encontrados - esperados
        )

        raise ValueError(
            f"Semana {semana}: se extrajeron "
            f"{len(df)} estados en lugar de 32.\n"
            f"Faltantes: {faltantes}\n"
            f"Extras: {extras}"
        )

    # --------------------------------------------------------
    # Duplicados
    # --------------------------------------------------------

    duplicados = df[
        df["ESTADO"].duplicated(
            keep=False
        )
    ]

    if not duplicados.empty:
        raise ValueError(
            f"Semana {semana}: "
            "hay estados duplicados:\n"
            f"{duplicados['ESTADO'].tolist()}"
        )

    # --------------------------------------------------------
    # Validación por estado
    # --------------------------------------------------------

    calculado = (
        df["DNG"]
        + df["DCSA"]
        + df["DG"]
    )

    errores = df[
        calculado
        != df["TOTAL_CONFIRMADOS"]
    ]

    if not errores.empty:

        columnas = [
            "ESTADO",
            "DNG",
            "DCSA",
            "DG",
            "TOTAL_CONFIRMADOS",
        ]

        raise ValueError(
            f"Semana {semana}: "
            "DNG + DCSA + DG != TOTAL "
            "en algunos estados:\n"
            f"{errores[columnas]}"
        )

    # --------------------------------------------------------
    # Sumas estatales
    # --------------------------------------------------------

    suma = {
        "DNG": int(df["DNG"].sum()),
        "DCSA": int(df["DCSA"].sum()),
        "DG": int(df["DG"].sum()),
        "TOTAL_CONFIRMADOS": int(
            df["TOTAL_CONFIRMADOS"].sum()
        ),
    }

    # --------------------------------------------------------
    # Comparar con TOTAL del PDF
    # --------------------------------------------------------

    if total_pdf is None:
        raise ValueError(
            f"Semana {semana}: "
            "no se pudo leer la fila TOTAL del PDF."
        )

    for campo in [
        "DNG",
        "DCSA",
        "DG",
        "TOTAL_CONFIRMADOS",
    ]:

        if suma[campo] != total_pdf[campo]:

            raise ValueError(
                f"Semana {semana}: "
                f"suma estatal de {campo} "
                f"({suma[campo]}) != "
                f"TOTAL del PDF "
                f"({total_pdf[campo]})."
            )

    # --------------------------------------------------------
    # Comparar con CSV nacional
    # --------------------------------------------------------

    if nacional is not None:

        fila_nacional = nacional[
            nacional["SEMANA"] == semana
        ]

        if len(fila_nacional) == 1:

            fila_nacional = (
                fila_nacional.iloc[0]
            )

            equivalencias = {
                "DNG": "DNG",
                "DCSA": "DCSA",
                "DG": "DG",
                "TOTAL_CONFIRMADOS":
                    "TOTAL_CONFIRMADOS",
            }

            for campo_estado, campo_nacional in equivalencias.items():

                if campo_nacional not in nacional.columns:
                    continue

                valor_nacional = int(
                    fila_nacional[
                        campo_nacional
                    ]
                )

                if (
                    suma[campo_estado]
                    != valor_nacional
                ):

                    raise ValueError(
                        f"Semana {semana}: "
                        f"suma estatal "
                        f"{campo_estado}="
                        f"{suma[campo_estado]} "
                        f"!= nacional "
                        f"{campo_nacional}="
                        f"{valor_nacional}"
                    )

    return suma


# ============================================================
# CASOS NUEVOS POR SEMANA
# ============================================================

def calcular_casos_semanales(df):
    """
    Los PDFs contienen acumulados.

    Para cada estado:
        casos_semana =
            acumulado_actual
            - acumulado_semana_anterior

    Semana 1 usa su propio acumulado.
    """

    df = df.sort_values(
        ["ESTADO", "SEMANA"]
    ).copy()

    pares = [
        ("DNG", "DNG_SEMANA"),
        ("DCSA", "DCSA_SEMANA"),
        ("DG", "DG_SEMANA"),
        (
            "TOTAL_CONFIRMADOS",
            "TOTAL_CONFIRMADOS_SEMANA",
        ),
    ]

    for acumulado, semanal in pares:

        diferencia = (
            df.groupby("ESTADO")[
                acumulado
            ]
            .diff()
        )

        df[semanal] = (
            diferencia.fillna(
                df[acumulado]
            )
        )

        df[semanal] = (
            df[semanal]
            .round()
            .astype(int)
        )

    return df


# ============================================================
# PROGRAMA PRINCIPAL
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Extrae datos semanales de dengue "
            "por entidad federativa."
        )
    )

    parser.add_argument(
        "--year",
        type=int,
        required=True,
        help="Año a procesar, por ejemplo 2025",
    )

    args = parser.parse_args()

    year = args.year

    carpeta = Path(
        f"Data/epidemiologia/{year}"
    )

    carpeta_salida = Path(
        "Data/epidemiologia/resultados"
    )

    carpeta_salida.mkdir(
        parents=True,
        exist_ok=True,
    )

    salida = (
        carpeta_salida
        / f"dengue_mexico_{year}_estados_semanal.csv"
    )

    nacional_path = (
        carpeta_salida
        / f"dengue_mexico_{year}_semanal.csv"
    )

    # --------------------------------------------------------
    # Comprobar carpeta
    # --------------------------------------------------------

    if not carpeta.exists():
        raise FileNotFoundError(
            f"No existe la carpeta: {carpeta}"
        )

    pdfs = list(
        carpeta.glob("Semana_*.pdf")
    )

    if not pdfs:
        raise FileNotFoundError(
            f"No se encontraron PDFs en {carpeta}"
        )

    pdfs = sorted(
        pdfs,
        key=lambda x: obtener_semana(x.name),
    )

    # --------------------------------------------------------
    # Cargar nacional
    # --------------------------------------------------------

    nacional = None

    if nacional_path.exists():

        nacional = pd.read_csv(
            nacional_path
        )

        print(
            f"Validación nacional: SÍ"
        )

    else:

        print(
            "Validación nacional: NO "
            "(no se encontró CSV nacional)"
        )

    # --------------------------------------------------------
    # Información inicial
    # --------------------------------------------------------

    print()
    print("=" * 68)
    print(
        "   EXTRACCIÓN EPIDEMIOLÓGICA "
        "DE DENGUE POR ESTADO"
    )
    print("=" * 68)

    print(f"Año: {year}")
    print(f"Carpeta: {carpeta}")
    print(
        f"PDF encontrados: {len(pdfs)}"
    )

    if nacional is not None:
        print("Validación nacional: SÍ")
    else:
        print("Validación nacional: NO")

    print("=" * 68)
    print()

    resultados = []

    # --------------------------------------------------------
    # Procesar PDFs
    # --------------------------------------------------------

    for pdf_path in pdfs:

        semana = obtener_semana(
            pdf_path.name
        )

        print(
            f"Procesando semana "
            f"{semana:02d}: "
            f"{pdf_path.name}"
        )

        try:
                            # --------------------------------------------------------
            # Fallback documentado: Semana 52 de 2025
            # --------------------------------------------------------
            # La tabla estatal existe en la página 6, pero este PDF
            # tiene una codificación interna diferente y pdfplumber
            # no reconstruye correctamente las filas.
            # --------------------------------------------------------

            if year == 2025 and semana == 52:

                print(
                    "  ⚠ Usando fallback documentado "
                    "para SE52 de 2025"
                )

                df_semana, total_pdf = (
                    datos_fijos_semana_52_2025()
                )

                pagina_num = 6

            else:

                with pdfplumber.open(
                    pdf_path
                ) as pdf:

                    (
                        pagina_num,
                        pagina,
                        texto,
                    ) = localizar_tabla_estatal(
                        pdf
                    )

                    df_semana, total_pdf = (
                        extraer_tabla_estatal(
                            texto
                        )
                    )




                suma = validar_semana(
                    df_semana,
                    total_pdf,
                    semana,
                    nacional,
                )

                df_semana.insert(
                    0,
                    "YEAR",
                    year,
                )

                df_semana.insert(
                    1,
                    "SEMANA",
                    semana,
                )

                df_semana[
                    "PAGINA_EXTRACCION"
                ] = pagina_num

                df_semana[
                    "ARCHIVO"
                ] = pdf_path.name

                resultados.append(
                    df_semana
                )

                print(
                    f"  ✓ Página estatal: "
                    f"{pagina_num}"
                )

                print(
                    "  ✓ Entidades: 32/32"
                )

                print(
                    "  ✓ Suma estatal: "
                    f"DNG={suma['DNG']:,} | "
                    f"DCSA={suma['DCSA']:,} | "
                    f"DG={suma['DG']:,} | "
                    f"Total="
                    f"{suma['TOTAL_CONFIRMADOS']:,}"
                )

                if nacional is not None:
                    print(
                        "  ✓ Coincide con "
                        "el CSV nacional"
                    )

                print()

        except Exception as e:

            print()
            print("=" * 68)
            print("ERROR DE EXTRACCIÓN")
            print("=" * 68)
            print(
                f"SEMANA  : {semana}"
            )
            print(
                f"ARCHIVO : {pdf_path.name}"
            )
            print(
                f"ERROR   : {e}"
            )
            print("=" * 68)

            raise

    # --------------------------------------------------------
    # Unir todo
    # --------------------------------------------------------

    df_final = pd.concat(
        resultados,
        ignore_index=True,
    )

    # --------------------------------------------------------
    # Casos nuevos semanales
    # --------------------------------------------------------

    df_final = calcular_casos_semanales(
        df_final
    )

    # --------------------------------------------------------
    # Orden final
    # --------------------------------------------------------

    columnas = [
        "YEAR",
        "SEMANA",
        "ESTADO",

        "DNG",
        "DCSA",
        "DG",
        "TOTAL_CONFIRMADOS",

        "DNG_SEMANA",
        "DCSA_SEMANA",
        "DG_SEMANA",
        "TOTAL_CONFIRMADOS_SEMANA",

        "INCIDENCIA_DNG",
        "INCIDENCIA_DCSA",
        "INCIDENCIA_DG",
        "INCIDENCIA_TOTAL",

        "PAGINA_EXTRACCION",
        "ARCHIVO",
    ]

    df_final = df_final[
        columnas
    ]

    df_final = df_final.sort_values(
        ["SEMANA", "ESTADO"]
    ).reset_index(drop=True)

    # --------------------------------------------------------
    # Guardar
    # --------------------------------------------------------

    df_final.to_csv(
        salida,
        index=False,
        encoding="utf-8-sig",
    )

    # --------------------------------------------------------
    # Resumen final
    # --------------------------------------------------------

    semanas = (
        df_final["SEMANA"]
        .nunique()
    )

    estados = (
        df_final["ESTADO"]
        .nunique()
    )

    print()
    print("=" * 68)
    print("EXTRACCIÓN TERMINADA")
    print("=" * 68)

    print(
        f"Semanas procesadas : {semanas}"
    )

    print(
        f"Estados             : {estados}"
    )

    print(
        f"Filas generadas     : "
        f"{len(df_final):,}"
    )

    print(
        f"Esperadas           : "
        f"{semanas * 32:,}"
    )

    print()
    print(
        f"Archivo generado:"
    )

    print(
        f"  {salida}"
    )

    print("=" * 68)


if __name__ == "__main__":
    main()