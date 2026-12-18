#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Descarga los Panorama Epidemiológicos de Dengue a partir de una
lista de URLs oficiales de la Secretaría de Salud.

Ejecución:

    python Code/graficas/01_descargar_panorama.py --anio 2026

Entrada:

    Data/epidemiologia/urls_2026.txt

Salida:

    Data/epidemiologia/2026/
        Semana_01.pdf
        Semana_02.pdf
        ...
"""

import argparse
import csv
import re
import sys
from pathlib import Path

import requests


# ==============================================================
# ARGUMENTOS
# ==============================================================

def obtener_argumentos():

    parser = argparse.ArgumentParser(
        description="Descarga panoramas epidemiológicos de dengue."
    )

    parser.add_argument(
        "--anio",
        type=int,
        required=True,
        help="Año epidemiológico. Ejemplo: 2026"
    )

    return parser.parse_args()


# ==============================================================
# RAÍZ DEL PROYECTO
# ==============================================================

def obtener_raiz_proyecto():

    return Path(__file__).resolve().parents[2]


# ==============================================================
# EXTRAER SEMANA DEL NOMBRE DEL PDF
# ==============================================================

def obtener_semana(url):

    nombre = url.split("/")[-1]

    # Ejemplos que debe reconocer:
    #
    # Pano_dengue_SE01.pdf
    # Pano_dengue_03.pdf
    # Pano_dengue__SE28.pdf
    # Pano_dengue_SE35.pdf
    # Pano_dengue_36.pdf

    coincidencia = re.search(
        r"(?:SE)?(\d{1,2})\.pdf$",
        nombre,
        re.IGNORECASE
    )

    if coincidencia:

        return int(coincidencia.group(1))

    return None


# ==============================================================
# DESCARGAR PDF
# ==============================================================

def descargar_pdf(url, destino):

    headers = {
        "User-Agent": (
            "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
            "AppleWebKit/537.36"
        )
    }

    respuesta = requests.get(
        url,
        headers=headers,
        timeout=120
    )

    respuesta.raise_for_status()

    contenido = respuesta.content

    # Verificar que realmente sea PDF

    if not contenido.startswith(b"%PDF"):

        raise ValueError(
            "El archivo recibido no parece ser un PDF."
        )

    destino.write_bytes(contenido)


# ==============================================================
# MAIN
# ==============================================================

def main():

    args = obtener_argumentos()

    anio = args.anio

    raiz = obtener_raiz_proyecto()

    carpeta_epidemiologia = (
        raiz
        / "Data"
        / "epidemiologia"
    )

    archivo_urls = (
        carpeta_epidemiologia
        / "urls"
        / f"urls_{anio}.txt"
    )

    carpeta_salida = (
        carpeta_epidemiologia
        / str(anio)
    )

    carpeta_salida.mkdir(
        parents=True,
        exist_ok=True
    )

    archivo_log = (
        carpeta_salida
        / f"log_descargas_{anio}.csv"
    )

    print("\n" + "=" * 70)
    print(" DESCARGA PANORAMA EPIDEMIOLÓGICO DE DENGUE")
    print("=" * 70)

    print(f"\nAño    : {anio}")
    print(f"URLs   : {archivo_urls}")
    print(f"Salida : {carpeta_salida}")

    # ----------------------------------------------------------
    # Verificar archivo de URLs
    # ----------------------------------------------------------

    if not archivo_urls.exists():

        print(
            f"\nERROR: No existe:\n{archivo_urls}"
        )

        sys.exit(1)

    # ----------------------------------------------------------
    # Leer URLs
    # ----------------------------------------------------------

    with open(
        archivo_urls,
        "r",
        encoding="utf-8"
    ) as archivo:

        urls = [
            linea.strip()
            for linea in archivo
            if linea.strip()
        ]

    print(
        f"\nURLs encontradas: {len(urls)}"
    )

    # ----------------------------------------------------------
    # Descargar
    # ----------------------------------------------------------

    registros = []

    for url in urls:

        nombre_original = url.split("/")[-1]

        semana = obtener_semana(url)

        # ------------------------------------------------------
        # No pudimos identificar semana
        # ------------------------------------------------------

        if semana is None:

            print(
                f"\nNo se pudo identificar semana:"
                f"\n{nombre_original}"
            )

            registros.append({
                "anio": anio,
                "semana": "",
                "archivo_original": nombre_original,
                "archivo_local": "",
                "url": url,
                "estado": "SEMANA_NO_IDENTIFICADA"
            })

            continue

        nombre_local = (
            f"Semana_{semana:02d}.pdf"
        )

        destino = (
            carpeta_salida
            / nombre_local
        )

        print(
            f"SE {semana:02d} | "
            f"{nombre_original:<25} -> ",
            end="",
            flush=True
        )

        # ------------------------------------------------------
        # Ya existe
        # ------------------------------------------------------

        if destino.exists():

            print("YA EXISTE")

            estado = "YA_EXISTE"

        else:

            try:

                descargar_pdf(
                    url,
                    destino
                )

                tamaño_mb = (
                    destino.stat().st_size
                    / 1024
                    / 1024
                )

                print(
                    f"OK ({tamaño_mb:.2f} MB)"
                )

                estado = "OK"

            except Exception as error:

                print(
                    f"ERROR: {error}"
                )

                estado = (
                    f"ERROR: {error}"
                )

        # ------------------------------------------------------
        # Log
        # ------------------------------------------------------

        registros.append({
            "anio": anio,
            "semana": semana,
            "archivo_original": nombre_original,
            "archivo_local": nombre_local,
            "url": url,
            "estado": estado
        })

    # ----------------------------------------------------------
    # GUARDAR LOG
    # ----------------------------------------------------------

    campos = [
        "anio",
        "semana",
        "archivo_original",
        "archivo_local",
        "url",
        "estado"
    ]

    with open(
        archivo_log,
        "w",
        newline="",
        encoding="utf-8"
    ) as archivo:

        writer = csv.DictWriter(
            archivo,
            fieldnames=campos
        )

        writer.writeheader()

        writer.writerows(
            registros
        )

    # ----------------------------------------------------------
    # RESUMEN
    # ----------------------------------------------------------

    ok = sum(
        r["estado"] == "OK"
        for r in registros
    )

    existentes = sum(
        r["estado"] == "YA_EXISTE"
        for r in registros
    )

    errores = len(registros) - ok - existentes

    print("\n" + "=" * 70)
    print(" RESUMEN")
    print("=" * 70)

    print(f"\nURLs             : {len(urls)}")
    print(f"Descargados      : {ok}")
    print(f"Ya existentes    : {existentes}")
    print(f"Errores          : {errores}")

    print(
        f"\nPDF:\n{carpeta_salida}"
    )

    print(
        f"\nLog:\n{archivo_log}"
    )

    print()


if __name__ == "__main__":
    main()