from pathlib import Path
import re
import unicodedata
import pandas as pd


# ============================================================
# CONFIGURACIÓN
# ============================================================

# FASTA que YA tiene nombres como:
# >IBT_IMSS_202418000029_DenV1
#
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
FASTA_INPUT = (
    "2025_11_Completo/"
    "DENV3_Yucatan_QuintanaRoo_para_GISAID_FormatName.fasta"
)
# Excel que contiene el metadata de ESTE batch
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
METADATA_INPUT = (
    "2025_11_Completo/"
    "Metadata_DENV3_Yucatan_QuintanaRoo_para_GISAID.xlsx"
)
# Nombre EXACTO de la hoja del Excel
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
METADATA_SHEET = "Metadata"  


'''
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
FASTA_INPUT = (
    "2024_01_18_DENV_Test/"
    "2024_01_18_DENV_AllTest_v2_FormatNAme.fasta"
)
# Excel que contiene el metadata de ESTE batch
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
METADATA_INPUT = (
    "2024_01_18_DENV_Test/"
    "METADATA IBT 180124 (DENV)_mod.xlsx"
)
# Nombre EXACTO de la hoja del Excel
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
METADATA_SHEET = "DENV IBT 180124"  
----
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
FASTA_INPUT = (
    "2025_08_11_DENV_Test2/"
    "2025_08_11_DENV_TestAll_v2_FormatName.fasta"
)
# Excel que contiene el metadata de ESTE batch
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
METADATA_INPUT = (
    "2025_08_11_DENV_Test2/"
    "METADATA IBT 110825 (ETV_2023)_mod.xlsx"
)
# Nombre EXACTO de la hoja del Excel
# >>>>> CAMBIA ESTO PARA CADA BATCH <<<<<
METADATA_SHEET = "METADATA ETV 2023"   '''
# ============================================================
# COLUMNAS DEL EXCEL
# ============================================================

COLUMNA_ID = "Folio Interno"
COLUMNA_ESTADO = "Estado"
COLUMNA_FECHA = "Fecha de toma"
COLUMNA_SEROTIPO = "Serotipo"

# ============================================================
# PAÍS
# ============================================================

COUNTRY = "Mexico"


# ============================================================
# ABREVIATURAS DE ESTADOS
# ============================================================
#
# El programa normaliza:
#
#   Nayarit       -> NAYARIT
#   NUEVO LEÓN    -> NUEVO LEON
#   Michoacán     -> MICHOACAN
#
# por lo que no importa si el Excel tiene mayúsculas,
# minúsculas o acentos.
#
# ------------------------------------------------------------
# CONFIRMADAS EN LOS NOMBRES DE REFERENCIA QUE REVISAMOS
# ------------------------------------------------------------

ABREVIATURAS_CONFIRMADAS = {

    "BAJA CALIFORNIA": "BCN",

    "CHIAPAS": "CHP",

    "CHIHUAHUA": "CHH",

    "COAHUILA": "COA",

    "COLIMA": "COL",

    "ESTADO DE MEXICO": "MEX",
    "MEXICO": "MEX",

    "MORELOS": "MOR",

    "NAYARIT": "NAY",

    "OAXACA": "OAX",

    "PUEBLA": "PUE",

    "QUINTANA ROO": "ROO",

    "SINALOA": "SIN",

    "SONORA": "SON",

    "TABASCO": "TAB",

    "VERACRUZ": "VER",

    "YUCATAN": "YUC",
}


# ------------------------------------------------------------
# ABREVIATURAS DE 3 LETRAS TODAVÍA NO CONFIRMADAS
# EN NUESTRO FASTA DE REFERENCIA
#
# Las dejamos separadas para saber cuáles debemos revisar.
# ------------------------------------------------------------

ABREVIATURAS_POR_CONFIRMAR = {

    "AGUASCALIENTES": "AGS",

    "BAJA CALIFORNIA SUR": "BCS",

    "CAMPECHE": "CAM",

    "CIUDAD DE MEXICO": "CMX",

    "DURANGO": "DGO",

    "GUANAJUATO": "GTO",

    "GUERRERO": "GRO",

    "HIDALGO": "HGO",

    "JALISCO": "JAL",

    "MICHOACAN": "MIC",

    "NUEVO LEON": "NLE",

    "QUERETARO": "QRO",

    "SAN LUIS POTOSI": "SLP",

    "TAMAULIPAS": "TAM",

    "TLAXCALA": "TLA",

    "ZACATECAS": "ZAC",
}


# Unimos ambos diccionarios para realizar la conversión.
ABREVIATURAS_ESTADOS = {
    **ABREVIATURAS_CONFIRMADAS,
    **ABREVIATURAS_POR_CONFIRMAR
}


# ============================================================
# ARCHIVOS DE SALIDA
# ============================================================

fasta_path = Path(FASTA_INPUT)
metadata_path = Path(METADATA_INPUT)


# Se genera en la MISMA carpeta que el FASTA de entrada
output_path = fasta_path.with_name(
    f"{fasta_path.stem}_GISAID_FINAL{fasta_path.suffix}"
)


# Tabla de trazabilidad
mapping_path = fasta_path.with_name(
    f"{fasta_path.stem}_GISAID_FINAL_mapping.tsv"
)


# ============================================================
# VALIDAR ARCHIVOS
# ============================================================

if not fasta_path.exists():

    raise FileNotFoundError(
        f"\nNo encontré el FASTA:\n"
        f"{fasta_path.resolve()}\n"
    )


if not metadata_path.exists():

    raise FileNotFoundError(
        f"\nNo encontré el Excel:\n"
        f"{metadata_path.resolve()}\n"
    )


# ============================================================
# LEER METADATA
# ============================================================

print("\nLeyendo metadata...")


df = pd.read_excel(
    metadata_path,
    sheet_name=METADATA_SHEET,
    dtype={
        COLUMNA_ID: str
    }
)


# Limpiar nombres de columnas
df.columns = (
    df.columns
    .astype(str)
    .str.strip()
)


# ============================================================
# VALIDAR COLUMNAS
# ============================================================

columnas_necesarias = [
    COLUMNA_ID,
    COLUMNA_ESTADO,
    COLUMNA_FECHA,
    COLUMNA_SEROTIPO
]


faltantes = [
    columna
    for columna in columnas_necesarias
    if columna not in df.columns
]


if faltantes:

    raise ValueError(
        "\nERROR: Faltan columnas en el Excel:\n\n"
        + "\n".join(faltantes)
        + "\n\nColumnas encontradas:\n\n"
        + "\n".join(df.columns)
    )


# ============================================================
# NORMALIZAR FOLIO INTERNO
# ============================================================

df[COLUMNA_ID] = (
    df[COLUMNA_ID]
    .astype(str)
    .str.strip()
    .str.replace(
        r"\.0$",
        "",
        regex=True
    )
)


# ============================================================
# VALIDAR FOLIOS DUPLICADOS
# ============================================================

duplicados = df[
    df[COLUMNA_ID].duplicated(
        keep=False
    )
]


if not duplicados.empty:

    print(
        "\nADVERTENCIA: "
        "Hay Folios Internos duplicados:\n"
    )

    print(
        duplicados[
            [
                COLUMNA_ID,
                COLUMNA_ESTADO,
                COLUMNA_FECHA
            ]
        ]
    )

    raise ValueError(
        "\nHay Folios Internos duplicados "
        "en el metadata."
    )


# ============================================================
# INDEXAR METADATA POR FOLIO
# ============================================================

metadata_por_folio = df.set_index(
    COLUMNA_ID
)


# ============================================================
# NORMALIZAR TEXTO
# ============================================================

def normalizar_texto(texto):

    """
    Ejemplos:

    Nayarit
        -> NAYARIT

    Nuevo León
        -> NUEVO LEON

    MICHOACÁN
        -> MICHOACAN
    """

    texto = str(texto).strip().upper()

    # Quitar acentos
    texto = unicodedata.normalize(
        "NFD",
        texto
    )

    texto = "".join(
        caracter
        for caracter in texto
        if unicodedata.category(caracter) != "Mn"
    )

    # Eliminar espacios repetidos
    texto = re.sub(
        r"\s+",
        " ",
        texto
    )

    return texto

# ============================================================
# NORMALIZAR SEROTIPO DEL METADATA
# ============================================================

def normalizar_serotipo_metadata(valor):
    """
    Normaliza diferentes formas de escribir el serotipo.

    Ejemplos:

    DenV1   -> DenV1
    DENV1   -> DenV1
    DENV 1  -> DenV1
    denv1   -> DenV1
    DenV 1  -> DenV1

    Solamente acepta serotipos 1, 2, 3 o 4.
    """

    if pd.isna(valor):
        raise ValueError(
            "\nERROR: SEROTIPO DE DENGUE vacío."
        )

    texto = str(valor).strip().upper()

    # Quitar espacios, guiones y guiones bajos
    texto = re.sub(r"[\s_-]+", "", texto)

    match = re.fullmatch(
        r"DENV([1-4])",
        texto
    )

    if not match:
        raise ValueError(
            "\nERROR: Serotipo del metadata no reconocido:\n"
            f"'{valor}'\n\n"
            "Se esperaba DenV1, DenV2, DenV3 o DenV4."
        )

    numero = match.group(1)

    return f"DenV{numero}"

# ============================================================
# OBTENER ABREVIATURA DEL ESTADO
# ============================================================

def obtener_abreviatura_estado(estado):

    if pd.isna(estado):

        raise ValueError(
            "\nERROR: Estado vacío en el metadata."
        )


    estado_original = str(
        estado
    ).strip()


    if not estado_original:

        raise ValueError(
            "\nERROR: Estado vacío en el metadata."
        )


    estado_normalizado = normalizar_texto(
        estado_original
    )


    if estado_normalizado not in ABREVIATURAS_ESTADOS:

        raise ValueError(
            "\nERROR: Estado no reconocido:\n\n"
            f"'{estado_original}'\n\n"
            "No generaré automáticamente una "
            "abreviatura para evitar crear un "
            "Virus name incorrecto."
        )


    abreviatura = ABREVIATURAS_ESTADOS[
        estado_normalizado
    ]


    # Saber si la abreviatura está confirmada
    if estado_normalizado in ABREVIATURAS_CONFIRMADAS:

        estado_abreviatura = "CONFIRMADA"

    else:

        estado_abreviatura = "POR_CONFIRMAR"


    return (
        estado_original,
        estado_normalizado,
        abreviatura,
        estado_abreviatura
    )


# ============================================================
# INTERPRETAR HEADER INTERMEDIO
# ============================================================

def interpretar_header(header):

    """
    Espera:

    IBT_IMSS_202418000029_DenV1

    Devuelve:

    codigo   = 202418000029
    serotipo = DenV1
    """


    match = re.fullmatch(
        r"IBT_IMSS_(\d+)_(DenV[1-4])",
        header,
        re.IGNORECASE
    )


    if not match:

        raise ValueError(
            "\nERROR: Header no reconocido:\n\n"
            f">{header}\n\n"
            "Se esperaba algo como:\n\n"
            ">IBT_IMSS_202418000029_DenV1"
        )


    codigo = match.group(1)


    numero_serotipo = re.search(
        r"[1-4]",
        match.group(2)
    ).group()


    serotipo = (
        f"DenV{numero_serotipo}"
    )


    return codigo, serotipo


# ============================================================
# OBTENER AÑO DE LA FECHA DE TOMA
# ============================================================

def obtener_anio(fecha):

    """
    Ejemplos:

    28/12/2023 -> 2023

    01/01/2024 -> 2024
    """


    if pd.isna(fecha):

        raise ValueError(
            "\nERROR: Fecha de toma vacía."
        )


    fecha_convertida = pd.to_datetime(
        fecha,
        dayfirst=True,
        errors="coerce"
    )


    if pd.isna(fecha_convertida):

        raise ValueError(
            "\nERROR: No pude interpretar "
            f"la fecha:\n{fecha}"
        )


    return str(
        fecha_convertida.year
    )


# ============================================================
# GENERAR VIRUS NAME
# ============================================================

def generar_virus_name(
    codigo,
    serotipo,
    abreviatura_estado,
    anio
):

    """
    Formato para muestra humana:

    hDenV1/Country/RegionAbbreviation-SampleID/year


    Ejemplo:

    hDenV1/Mexico/NAY-202418000029/2023
    """


    return (
        f"h{serotipo}/"
        f"{COUNTRY}/"
        f"{abreviatura_estado}-IBT_IMSS_{codigo}/"
        f"{anio}"
    )


# ============================================================
# PROCESAR FASTA
# ============================================================

registros = []

headers_nuevos = []


print(
    "\nProcesando FASTA...\n"
)


with open(
    fasta_path,
    "r",
    encoding="utf-8"
) as entrada, open(
    output_path,
    "w",
    encoding="utf-8"
) as salida:


    for linea in entrada:


        # ----------------------------------------------------
        # SECUENCIA
        # ----------------------------------------------------

        if not linea.startswith(">"):

            # La secuencia NO se modifica
            salida.write(linea)

            continue


        # ----------------------------------------------------
        # HEADER ORIGINAL
        # ----------------------------------------------------

        header_original = (
            linea[1:].strip()
        )


        # ----------------------------------------------------
        # EXTRAER CÓDIGO Y SEROTIPO
        # ----------------------------------------------------

        codigo, serotipo = interpretar_header(
            header_original
        )


        # ----------------------------------------------------
        # BUSCAR FOLIO EN EL EXCEL
        # ----------------------------------------------------

        if codigo not in metadata_por_folio.index:

            raise ValueError(
                "\nERROR:\n\n"
                f"El Folio Interno {codigo} "
                "del FASTA no existe en el Excel.\n\n"
                "Header:\n"
                f">{header_original}"
            )


        fila = metadata_por_folio.loc[
            codigo
        ]

                # ----------------------------------------------------
        # VALIDAR SEROTIPO FASTA VS METADATA
        # ----------------------------------------------------

        serotipo_metadata = normalizar_serotipo_metadata(
            fila[COLUMNA_SEROTIPO]
        )

        if serotipo != serotipo_metadata:

            raise ValueError(
                "\n"
                "==============================================\n"
                "ERROR: SEROTIPO NO COINCIDE\n"
                "==============================================\n\n"
                f"Folio Interno: {codigo}\n"
                f"Header FASTA:  >{header_original}\n\n"
                f"Serotipo FASTA:    {serotipo}\n"
                f"Serotipo metadata: {serotipo_metadata}\n"
                f"Valor original en '{COLUMNA_SEROTIPO}': "
                f"{fila[COLUMNA_SEROTIPO]}\n\n"
                "El FASTA GISAID no será generado correctamente "
                "hasta resolver esta discrepancia."
            )


        # ----------------------------------------------------
        # ESTADO
        # ----------------------------------------------------

        (
            estado_original,
            estado_normalizado,
            abreviatura_estado,
            validacion_abreviatura

        ) = obtener_abreviatura_estado(

            fila[COLUMNA_ESTADO]

        )


        # ----------------------------------------------------
        # AÑO DE FECHA DE TOMA
        # ----------------------------------------------------

        anio = obtener_anio(
            fila[COLUMNA_FECHA]
        )


        # ----------------------------------------------------
        # GENERAR VIRUS NAME GISAID
        # ----------------------------------------------------

        nuevo_header = generar_virus_name(
            codigo,
            serotipo,
            abreviatura_estado,
            anio
        )


        # ----------------------------------------------------
        # GUARDAR
        # ----------------------------------------------------

        headers_nuevos.append(
            nuevo_header
        )


        registros.append({



            "Folio Interno":

                codigo,

            "Serotipo FASTA":

                serotipo,

            "Serotipo metadata":

                serotipo_metadata,

            "Validacion serotipo":

                "COINCIDE",

            "Estado metadata":

                estado_original,

            "Estado normalizado":

                estado_normalizado,

            "Abreviatura":

                abreviatura_estado,

            "Validacion abreviatura":

                validacion_abreviatura,

            "Fecha de toma":

                fila[COLUMNA_FECHA],

            "Año":

                anio,

            "Header anterior":

                header_original,

            "Virus name GISAID":

                nuevo_header
        })


        salida.write(
            f">{nuevo_header}\n"
        )


# ============================================================
# VALIDAR DUPLICADOS
# ============================================================

if len(headers_nuevos) != len(
    set(headers_nuevos)
):


    duplicados = sorted({

        header

        for header in headers_nuevos

        if headers_nuevos.count(
            header
        ) > 1

    })


    raise ValueError(
        "\nERROR: Se generaron "
        "Virus name duplicados:\n\n"
        + "\n".join(
            duplicados
        )
    )


# ============================================================
# CREAR MAPPING
# ============================================================

df_mapping = pd.DataFrame(
    registros
)


df_mapping.to_csv(
    mapping_path,
    sep="\t",
    index=False
)


# ============================================================
# RESUMEN
# ============================================================

print(
    "\n=============================================="
)

print(
    " FASTA GISAID - MUESTRAS HUMANAS"
)

print(
    "=============================================="
)


print(
    f"\nSecuencias procesadas: "
    f"{len(registros)}"
)


print(
    "\nCambios:\n"
)


for registro in registros:


    print(
        f"Folio:       "
        f"{registro['Folio Interno']}"
    )


    print(
        f"Estado:      "
        f"{registro['Estado metadata']}"
    )


    print(
        f"Abreviatura: "
        f"{registro['Abreviatura']} "
        f"[{registro['Validacion abreviatura']}]"
    )


    print(
        f"Año:         "
        f"{registro['Año']}"
    )


    print(
        f"Antes:       "
        f">{registro['Header anterior']}"
    )


    print(
        f"GISAID:      "
        f">{registro['Virus name GISAID']}"
    )


    print()


print(
    "----------------------------------------------"
)


print(
    "\nFASTA generado:"
)

print(
    output_path
)


print(
    "\nMapping generado:"
)

print(
    mapping_path
)


print(
    "\nEl FASTA de entrada NO fue modificado."
)


# ============================================================
# AVISO SOBRE ABREVIATURAS POR CONFIRMAR
# ============================================================

por_confirmar = df_mapping[
    df_mapping[
        "Validacion abreviatura"
    ] == "POR_CONFIRMAR"
]


if not por_confirmar.empty:

    print(
        "\n"
        "**********************************************"
    )

    print(
        " ATENCIÓN: ABREVIATURAS POR CONFIRMAR"
    )

    print(
        "**********************************************"
    )

    print(
        "\nEstas abreviaturas NO aparecieron "
        "en nuestro FASTA de referencia:\n"
    )


    resumen = (
        por_confirmar[
            [
                "Estado metadata",
                "Abreviatura"
            ]
        ]
        .drop_duplicates()
    )


    for _, fila in resumen.iterrows():

        print(
            f"  {fila['Estado metadata']} "
            f"-> {fila['Abreviatura']}"
        )


    print(
        "\nRevísalas antes de subir "
        "el batch a GISAID."
    )


print(
    "\n==============================================\n"
)