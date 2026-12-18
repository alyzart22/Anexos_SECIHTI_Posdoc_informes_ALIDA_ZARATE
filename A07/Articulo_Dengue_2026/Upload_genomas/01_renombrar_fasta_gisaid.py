from pathlib import Path
import re

# ============================================================
# CONFIGURACIÓN
# ============================================================

# >>>>> AQUÍ PONES EL NOMBRE DE TU ARCHIVO FASTA <<<<<
#FASTA_INPUT = "2024_01_18_DENV_Test/2024_01_18_DENV_AllTest_v2.fasta"
#FASTA_INPUT = "2025_08_11_DENV_Test2/2025_08_11_DENV_TestAll_v2.fasta"
FASTA_INPUT = "2025_11_Completo/DENV3_Yucatan_QuintanaRoo_para_GISAID.fasta"

# Prefijo que tendrán todas las muestras
PREFIX = "IBT_IMSS"


# ============================================================
# NO ES NECESARIO MODIFICAR NADA DEBAJO DE ESTA LÍNEA
# ============================================================

input_path = Path(FASTA_INPUT)

# FASTA de salida.
# Se genera EN LA MISMA CARPETA que el FASTA original.
output_path = input_path.with_name(
    f"{input_path.stem}_FormatName{input_path.suffix}"
)

# Tabla de equivalencias.
# También se genera en la misma carpeta.
mapping_path = input_path.with_name(
    f"{input_path.stem}_GISAID_mapping.tsv"
)


# ============================================================
# FUNCIÓN PARA GENERAR EL NUEVO NOMBRE
# ============================================================

def generar_nuevo_nombre(header):
    """
    Reconoce dos formatos de encabezado.

    FORMATO 1:
    Consensus_DenV1_202418000029_S9_Q_hDenV1_2...
    ->
    IBT_IMSS_202418000029_DenV1

    FORMATO 2:
    202318001268_Q_hDenV3_2
    ->
    IBT_IMSS_202318001268_DenV3
    """

    # ========================================================
    # FORMATO 1
    # Debe comenzar con:
    # Consensus_DenV#_CODIGO
    # ========================================================

    match_formato1 = re.search(
        r"^Consensus_(DenV[1-4])_(\d+)(?:_|$)",
        header,
        re.IGNORECASE
    )

    if match_formato1:

        serotipo_original = match_formato1.group(1)
        codigo = match_formato1.group(2)

        numero_serotipo = re.search(
            r"[1-4]",
            serotipo_original
        ).group()

        serotipo = f"DenV{numero_serotipo}"

        nuevo_nombre = f"{PREFIX}_{codigo}_{serotipo}"

        return nuevo_nombre, "FORMATO_1"


    # ========================================================
    # FORMATO 2
    #
    # CODIGO_Q_hDenV#
    #
    # Ejemplo:
    # 202318001268_Q_hDenV3_2
    # ========================================================

    match_formato2 = re.search(
        r"^(\d+)_Q_h(DenV[1-4])(?:_|$)",
        header,
        re.IGNORECASE
    )

    if match_formato2:

        codigo = match_formato2.group(1)
        serotipo_original = match_formato2.group(2)

        numero_serotipo = re.search(
            r"[1-4]",
            serotipo_original
        ).group()

        serotipo = f"DenV{numero_serotipo}"

        nuevo_nombre = f"{PREFIX}_{codigo}_{serotipo}"

        return nuevo_nombre, "FORMATO_2"

    # ========================================================
    # FORMATO 3 como el bathc 2025 complete
    #
    # UIMY_CODIGO_S##_hDenV#
    #
    # Ejemplo:
    # UIMY_202318002197_S38_hDenV3
    # ->
    # IBT_IMSS_202318002197_DenV3
    # ========================================================

    match_formato3 = re.search(
        r"^UIMY_(\d+)_S\d+_h(DenV[1-4])(?:_|$)",
        header,
        re.IGNORECASE
    )

    if match_formato3:

        codigo = match_formato3.group(1)
        serotipo_original = match_formato3.group(2)

        numero_serotipo = re.search(
            r"[1-4]",
            serotipo_original
        ).group()

        serotipo = f"DenV{numero_serotipo}"

        nuevo_nombre = f"{PREFIX}_{codigo}_{serotipo}"

        return nuevo_nombre, "FORMATO_3"
    # ========================================================
    # NO RECONOCIDO
    # ========================================================

    raise ValueError(
        "\nERROR: No pude reconocer el formato del encabezado:\n"
        f">{header}\n"
    )

# ============================================================
# VALIDAR QUE EXISTA EL FASTA
# ============================================================

if not input_path.exists():

    raise FileNotFoundError(
        f"\nNo encontré el archivo:\n"
        f"{input_path.resolve()}\n"
        f"\nRevisa FASTA_INPUT."
    )


# ============================================================
# PROCESAMIENTO
# ============================================================

headers_originales = []
headers_nuevos = []
formatos = []

with open(input_path, "r") as entrada, \
     open(output_path, "w") as salida:

    for linea in entrada:

        if linea.startswith(">"):

            header_original = linea[1:].strip()

            nuevo_header, formato = generar_nuevo_nombre(
                header_original
            )

            headers_originales.append(header_original)
            headers_nuevos.append(nuevo_header)
            formatos.append(formato)

            salida.write(f">{nuevo_header}\n")

        else:

            # IMPORTANTE:
            # La secuencia se copia exactamente como está.
            salida.write(linea)


# ============================================================
# VALIDAR DUPLICADOS
# ============================================================

if len(headers_nuevos) != len(set(headers_nuevos)):

    duplicados = sorted({
        x
        for x in headers_nuevos
        if headers_nuevos.count(x) > 1
    })

    raise ValueError(
        "\nERROR: Se generaron identificadores duplicados:\n\n"
        + "\n".join(duplicados)
    )


# ============================================================
# CREAR TABLA DE EQUIVALENCIAS
# ============================================================

with open(mapping_path, "w") as mapping:

    mapping.write(
        "original_header\tgisaid_header\tformato_detectado\n"
    )

    for original, nuevo, formato in zip(
        headers_originales,
        headers_nuevos,
        formatos
    ):

        mapping.write(
            f"{original}\t{nuevo}\t{formato}\n"
        )


# ============================================================
# RESUMEN
# ============================================================

print("\n==============================================")
print(" RENOMBRADO FASTA PARA GISAID")
print("==============================================")

print(f"\nArchivo original:")
print(f"  {input_path}")

print(f"\nSecuencias encontradas:")
print(f"  {len(headers_nuevos)}")

print("\nCambios:")

for original, nuevo, formato in zip(
    headers_originales,
    headers_nuevos,
    formatos
):

    print(f"\n  {original}")
    print(f"       -> {nuevo}")
    print(f"          [{formato}]")


print("\n----------------------------------------------")

print("\nFASTA generado:")
print(f"  {output_path}")

print("\nTabla de equivalencias:")
print(f"  {mapping_path}")

print("\nEl FASTA original NO fue modificado.")

print("\n==============================================\n")