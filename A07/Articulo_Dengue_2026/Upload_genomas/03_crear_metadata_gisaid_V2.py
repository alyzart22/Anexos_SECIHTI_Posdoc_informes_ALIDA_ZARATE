from pathlib import Path
from collections import Counter
import re
import unicodedata
import pandas as pd


# ============================================================
# CONFIGURACIÓN
# ============================================================

# >>>>> MODIFICAR PARA CADA BATCH <<<<<

FASTA_INPUT = "2025_11_Completo/DENV3_Yucatan_QuintanaRoo_para_GISAID_FormatName_GISAID_FINAL.fasta"

METADATA_INPUT = "2025_11_Completo/Metadata_DENV3_Yucatan_QuintanaRoo_para_GISAID.xlsx"

METADATA_SHEET = "Metadata"


# ============================================================
# COLUMNAS DEL EXCEL ORIGINAL
# ============================================================

COLUMNA_ID = "IdSeq"
COLUMNA_ESTADO = "Estado"
COLUMNA_FECHA = "Fecha de toma"
COLUMNA_SEXO = "Sexo"
COLUMNA_EDAD = "Edad (años)"
COLUMNA_ESTATUS = "Tipo de paciente"


# ============================================================
# CAMPOS FIJOS PARA GISAID
# ============================================================

CONTINENT = "North America"

COUNTRY = "Mexico"

ORIGINATING_LAB = (
    "Instituto Mexicano del Seguro Social (IMSS)"
)

ADDRESS = (
    "Instituto Mexicano del Seguro Social (IMSS) "
    "Avenida Jacarandas 02990 Mexico City Mexico"
)

SUBMITTING_LAB = (
    "Instituto de Biotecnologia, UNAM"
)

ADDRESS_SUB = (
    "Instituto de Biotecnologia, UNAM "
    "Av. Universidad 2001, Col. Chamilpa "
    "62120 Cuernavaca Mexico"
)

SEQUENCING_TECHNOLOGY = "Illumina Artic v.4.1"


# ============================================================
# RUTAS
# ============================================================

fasta_path = Path(FASTA_INPUT)
metadata_path = Path(METADATA_INPUT)

# El Excel generado se guarda en la misma carpeta del FASTA.

output_path = fasta_path.with_name(
    f"{fasta_path.stem}_METADATA_GISAID.xlsx"
)


# ============================================================
# VALIDAR ARCHIVOS
# ============================================================

if not fasta_path.is_file():

    raise FileNotFoundError(
        "\nNo encontré el FASTA:\n"
        f"{fasta_path.resolve()}\n"
    )

if not metadata_path.is_file():

    raise FileNotFoundError(
        "\nNo encontré el Excel:\n"
        f"{metadata_path.resolve()}\n"
    )


# ============================================================
# LEER METADATA
# ============================================================

print("\nLeyendo metadata...")

df = pd.read_excel(
    metadata_path,
    sheet_name=METADATA_SHEET,
    dtype=str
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
    COLUMNA_SEXO,
    COLUMNA_EDAD,
    COLUMNA_ESTATUS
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
# NORMALIZAR IdSeq
# ============================================================

df[COLUMNA_ID] = (
    df[COLUMNA_ID]
    .astype("string")
    .str.strip()
    .str.replace(
        r"\.0$",
        "",
        regex=True
    )
)

# Eliminar filas que no tengan identificador.

df = df[
    df[COLUMNA_ID].notna()
    & (df[COLUMNA_ID] != "")
].copy()


# ============================================================
# VALIDAR IdSeq DUPLICADOS
# ============================================================

duplicados = df[
    df[COLUMNA_ID].duplicated(
        keep=False
    )
]

if not duplicados.empty:

    print(
        "\nERROR: Hay valores IdSeq duplicados:\n"
    )

    print(
        duplicados[
            [
                COLUMNA_ID,
                COLUMNA_ESTADO,
                COLUMNA_FECHA
            ]
        ].to_string(index=False)
    )

    raise ValueError(
        "\nHay identificadores duplicados "
        "en el Excel de metadata."
    )


# ============================================================
# INDEXAR METADATA
# ============================================================

metadata_por_id = df.set_index(
    COLUMNA_ID
)


# ============================================================
# NORMALIZAR TEXTO
# ============================================================

def normalizar_texto(texto):

    texto = str(texto).strip().upper()

    texto = unicodedata.normalize(
        "NFD",
        texto
    )

    texto = "".join(
        caracter
        for caracter in texto
        if unicodedata.category(caracter) != "Mn"
    )

    texto = re.sub(
        r"\s+",
        " ",
        texto
    )

    return texto


# ============================================================
# NOMBRES NORMALIZADOS DE LOS ESTADOS
# ============================================================

NOMBRES_ESTADOS = {

    "AGUASCALIENTES": "Aguascalientes",
    "BAJA CALIFORNIA": "Baja California",
    "BAJA CALIFORNIA SUR": "Baja California Sur",
    "CAMPECHE": "Campeche",
    "CHIAPAS": "Chiapas",
    "CHIHUAHUA": "Chihuahua",
    "CIUDAD DE MEXICO": "Ciudad de Mexico",
    "CDMX": "Ciudad de Mexico",
    "DISTRITO FEDERAL": "Ciudad de Mexico",
    "COAHUILA": "Coahuila",
    "COLIMA": "Colima",
    "DURANGO": "Durango",
    "ESTADO DE MEXICO": "Estado de Mexico",
    "MEXICO": "Estado de Mexico",
    "GUANAJUATO": "Guanajuato",
    "GUERRERO": "Guerrero",
    "HIDALGO": "Hidalgo",
    "JALISCO": "Jalisco",
    "MICHOACAN": "Michoacan",
    "MORELOS": "Morelos",
    "NAYARIT": "Nayarit",
    "NUEVO LEON": "Nuevo Leon",
    "OAXACA": "Oaxaca",
    "PUEBLA": "Puebla",
    "QUERETARO": "Queretaro",
    "QUINTANA ROO": "Quintana Roo",
    "SAN LUIS POTOSI": "San Luis Potosi",
    "SINALOA": "Sinaloa",
    "SONORA": "Sonora",
    "TABASCO": "Tabasco",
    "TAMAULIPAS": "Tamaulipas",
    "TLAXCALA": "Tlaxcala",
    "VERACRUZ": "Veracruz",
    "YUCATAN": "Yucatan",
    "ZACATECAS": "Zacatecas"
}


# ============================================================
# NORMALIZAR ESTADO
# ============================================================

def obtener_estado(estado):

    if pd.isna(estado):

        raise ValueError(
            "\nERROR: Estado vacío en el metadata."
        )

    estado_original = str(estado).strip()

    estado_normalizado = normalizar_texto(
        estado_original
    )

    if estado_normalizado not in NOMBRES_ESTADOS:

        raise ValueError(
            "\nERROR: Estado no reconocido:\n"
            f"'{estado_original}'"
        )

    return NOMBRES_ESTADOS[
        estado_normalizado
    ]


# ============================================================
# COLLECTION DATE
# ============================================================

def obtener_collection_date(fecha):

    """
    Convierte:

    25/04/2023 -> 2023-04-25

    También reconoce fechas almacenadas
    como datetime en Excel.
    """

    if pd.isna(fecha):

        raise ValueError(
            "\nERROR: Fecha de toma vacía."
        )

    texto = str(fecha).strip()

    formatos_fecha = [
        "%d/%m/%Y",
        "%Y-%m-%d",
        "%Y-%m-%d %H:%M:%S",
        "%d/%m/%Y %H:%M:%S"
    ]

    for formato in formatos_fecha:

        fecha_convertida = pd.to_datetime(
            texto,
            format=formato,
            errors="coerce"
        )

        if not pd.isna(fecha_convertida):

            return fecha_convertida.strftime(
                "%Y-%m-%d"
            )

    raise ValueError(
        "\nERROR: No pude interpretar la fecha:\n"
        f"'{fecha}'"
    )


# ============================================================
# NORMALIZAR GENDER
# ============================================================

def obtener_gender(sexo):

    if pd.isna(sexo):

        return "unknown"

    sexo = normalizar_texto(sexo)

    if sexo in {
        "",
        "NAN",
        "NA",
        "N/A",
        "ND",
        "NO DISPONIBLE",
        "DESCONOCIDO",
        "UNKNOWN"
    }:

        return "unknown"

    if sexo in {
        "F",
        "FEMALE",
        "FEMENINO"
    }:

        return "Female"

    if sexo in {
        "M",
        "MALE",
        "MASCULINO"
    }:

        return "Male"

    raise ValueError(
        "\nERROR: Sexo no reconocido:\n"
        f"'{sexo}'\n"
        "Valores esperados: F, M o vacío."
    )


# ============================================================
# NORMALIZAR EDAD
# ============================================================

def obtener_edad(edad):

    if pd.isna(edad):

        return ""

    texto = str(edad).strip()

    if texto.lower() in {
        "",
        "nan",
        "na",
        "n/a",
        "nd",
        "unknown"
    }:

        return ""

    try:

        numero = float(texto)

        if not 0 <= numero <= 130:

            raise ValueError(
                "Edad fuera del rango esperado."
            )

        if numero.is_integer():

            return int(numero)

        return numero

    except ValueError:

        raise ValueError(
            "\nERROR: Edad no reconocida o inválida:\n"
            f"'{edad}'"
        )

# ============================================================
# NORMALIZAR PATIENT STATUS
# ============================================================

def obtener_patient_status(estatus):

    if pd.isna(estatus):
        return "unknown"

    estatus_original = str(estatus).strip()

    estatus_normalizado = normalizar_texto(
        estatus_original
    )

    # Valores sin información
    if estatus_normalizado in {
        "",
        "NAN",
        "NA",
        "N/A",
        "ND",
        "NO DISPONIBLE",
        "DESCONOCIDO",
        "UNKNOWN"
    }:
        return "unknown"

    # Paciente hospitalizado
    if estatus_normalizado in {
        "HOSPITALIZADO",
        "HOSPITALIZADA",
        "HOSPITALIZED"
    }:
        return "Hospitalized"

    # Paciente ambulatorio
    if estatus_normalizado in {
        "AMBULATORIO",
        "AMBULATORIA",
        "AMBULATORY"
    }:
        return "Ambulatory"

    # Paciente fallecido
    if estatus_normalizado in {
        "FALLECIDO",
        "FALLECIDA",
        "DEFUNCION",
        "DECEASED"
    }:
        return "Deceased"

    # Paciente dado de alta
    if estatus_normalizado in {
        "LIBERADO",
        "LIBERADA",
        "ALTA",
        "RELEASED"
    }:
        return "Released"

    # Paciente vivo
    if estatus_normalizado in {
        "VIVO",
        "VIVA",
        "LIVE"
    }:
        return "Live"

    # Detener el programa si aparece un valor desconocido
    raise ValueError(
        "\nERROR: Patient status no reconocido:\n"
        f"Valor original: '{estatus_original}'\n"
        "Revisa este valor antes de continuar."
    )
# ============================================================
# INTERPRETAR NUEVO HEADER FASTA
# ============================================================
# ============================================================
# INTERPRETAR HEADER FINAL GISAID
# ============================================================

def interpretar_header(header):

    """
    Ejemplos:

    hDenV3/Mexico/YUC-IBT_IMSS_202318002197/2023
    hDenV3/Mexico/ROO-IBT_IMSS_202318002811/2023

    Extrae:

    IdSeq    = 202318002197
    Serotype = DENV3
    """

    match = re.fullmatch(
        r"hDenV([1-4])/Mexico/"
        r"[A-Za-z]{3}-IBT_IMSS_(\d+)/(\d{4})",
        header,
        re.IGNORECASE
    )

    if not match:

        raise ValueError(
            "\nERROR: Header FASTA no reconocido:\n\n"
            f">{header}\n\n"
            "Se esperaba algo como:\n"
            ">hDenV3/Mexico/YUC-IBT_IMSS_202318002197/2023"
        )

    numero_serotipo = match.group(1)

    codigo = match.group(2)

    serotipo = f"DENV{numero_serotipo}"

    return codigo, serotipo


# ============================================================
# LEER HEADERS DEL FASTA
# ============================================================

print("\nLeyendo FASTA...")

headers = []

with open(
    fasta_path,
    "r",
    encoding="utf-8"
) as fasta:

    for linea in fasta:

        if linea.startswith(">"):

            header = linea[1:].strip()

            headers.append(header)

if not headers:

    raise ValueError(
        "\nERROR: El FASTA no contiene headers."
    )


# ============================================================
# VALIDAR HEADERS DUPLICADOS
# ============================================================

conteo_headers = Counter(headers)

duplicados_headers = sorted([
    header
    for header, cantidad in conteo_headers.items()
    if cantidad > 1
])

if duplicados_headers:

    raise ValueError(
        "\nERROR: Headers duplicados en el FASTA:\n\n"
        + "\n".join(duplicados_headers)
    )


# ============================================================
# INTERPRETAR TODOS LOS HEADERS
# ============================================================

headers_interpretados = []

for header in headers:

    codigo, serotipo = interpretar_header(header)

    headers_interpretados.append(
        (header, codigo, serotipo)
    )


# ============================================================
# VALIDAR QUE TODOS LOS IdSeq EXISTAN EN EL EXCEL
# ============================================================

ids_faltantes = sorted({
    codigo
    for header, codigo, serotipo in headers_interpretados
    if codigo not in metadata_por_id.index
})

if ids_faltantes:

    raise ValueError(
        "\nERROR: Los siguientes IdSeq del FASTA "
        "no existen en el Excel:\n\n"
        + "\n".join(ids_faltantes)
        + f"\n\nTotal de IdSeq faltantes: "
        f"{len(ids_faltantes)}"
    )

print(
    "\nValidación exitosa: todos los IdSeq "
    "del FASTA existen en el metadata."
)


# ============================================================
# CREAR METADATA GISAID
# ============================================================

print(
    f"\nCreando metadata para "
    f"{len(headers)} secuencias...\n"
)

registros = []

for header, codigo, serotipo in headers_interpretados:

    # --------------------------------------------------------
    # BUSCAR IdSeq EN EL EXCEL
    # --------------------------------------------------------

    fila = metadata_por_id.loc[codigo]

    try:

        # ----------------------------------------------------
        # COLLECTION DATE
        # ----------------------------------------------------

        collection_date = obtener_collection_date(
            fila[COLUMNA_FECHA]
        )
                # ----------------------------------------------------
        # VALIDAR AÑO DEL HEADER VS METADATA
        # ----------------------------------------------------

        anio_header = header.rsplit("/", 1)[-1]

        anio_metadata = collection_date[:4]

        if anio_header != anio_metadata:

            raise ValueError(
                "\nERROR: El año del header no coincide "
                "con la fecha de toma.\n\n"
                f"IdSeq: {codigo}\n"
                f"Año header: {anio_header}\n"
                f"Fecha de toma: {collection_date}\n"
                f"Año metadata: {anio_metadata}\n"
            )

        # ----------------------------------------------------
        # ESTADO
        # ----------------------------------------------------

        estado = obtener_estado(
            fila[COLUMNA_ESTADO]
        )

        # ----------------------------------------------------
        # LOCATION
        # ----------------------------------------------------

        location = (
            f"{CONTINENT} / "
            f"{COUNTRY} / "
            f"{estado}"
        )

        # ----------------------------------------------------
        # GENDER
        # ----------------------------------------------------

        gender = obtener_gender(
            fila[COLUMNA_SEXO]
        )

        # ----------------------------------------------------
        # PATIENT AGE
        # ----------------------------------------------------

        patient_age = obtener_edad(
            fila[COLUMNA_EDAD]
        )
        # ----------------------------------------------------
        # PATIENT STATUS
        # ----------------------------------------------------

        patient_status = obtener_patient_status(
            fila[COLUMNA_ESTATUS]
        )

    except ValueError as error:

        raise ValueError(
            f"\nERROR EN LA MUESTRA: {codigo}\n"
            f"Header: {header}\n"
            f"{error}"
        ) from error

    # --------------------------------------------------------
    # GUARDAR REGISTRO
    # --------------------------------------------------------

    registros.append({

        "Virus name":
            header,

        "Serotype":
            serotipo,

        "Collection date":
            collection_date,

        "Location":
            location,

        "Gender":
            gender,

        "Patient age":
            patient_age,

        "Patient status":
            patient_status,

        "Originating lab":
            ORIGINATING_LAB,

        "Address":
            ADDRESS,

        "Sample ID given by the sample provider":
            codigo,

        "Submitting lab":
            SUBMITTING_LAB,

        "Address_sub":
            ADDRESS_SUB,

        "Sequencing technology":
            SEQUENCING_TECHNOLOGY

    })


# ============================================================
# CREAR DATAFRAME FINAL
# ============================================================

df_gisaid = pd.DataFrame(
    registros
)


# ============================================================
# VALIDACIONES FINALES
# ============================================================

if len(df_gisaid) != len(headers):

    raise ValueError(
        "\nERROR: El número de filas generado "
        "no coincide con el número de secuencias."
    )

if df_gisaid["Virus name"].duplicated().any():

    raise ValueError(
        "\nERROR: Hay Virus name duplicados "
        "en el metadata final."
    )

if df_gisaid["Virus name"].tolist() != headers:

    raise ValueError(
        "\nERROR: El orden del metadata "
        "no coincide con el FASTA."
    )


# ============================================================
# GUARDAR EXCEL
# ============================================================

print("\nGuardando Excel...")

with pd.ExcelWriter(
    output_path,
    engine="openpyxl"
) as writer:

    df_gisaid.to_excel(
        writer,
        sheet_name="Metadata",
        index=False
    )


# ============================================================
# RESUMEN
# ============================================================

print("\n==============================================")
print(" METADATA GISAID GENERADO - VERSION 2")
print("==============================================")

print(
    f"\nSecuencias FASTA: "
    f"{len(headers)}"
)

print(
    f"Filas metadata:    "
    f"{len(df_gisaid)}"
)

print(
    f"Columnas generadas: "
    f"{len(df_gisaid.columns)}"
)

print("\nSerotipos:")

print(
    df_gisaid["Serotype"]
    .value_counts()
    .to_string()
)

print("\nGender:")

print(
    df_gisaid["Gender"]
    .value_counts()
    .to_string()
)

print("\nEstados:")

print(
    df_gisaid["Location"]
    .value_counts()
    .to_string()
)

print("\nAños de colección:")

print(
    df_gisaid["Collection date"]
    .str[:4]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\nPatient status:")

print(
    df_gisaid["Patient status"]
    .value_counts()
    .to_string()
)

print("\n----------------------------------------------")

print("\nExcel generado:")

print(output_path)

print(
    "\nEl FASTA y el Excel originales "
    "NO fueron modificados."
)

print("\n==============================================\n")