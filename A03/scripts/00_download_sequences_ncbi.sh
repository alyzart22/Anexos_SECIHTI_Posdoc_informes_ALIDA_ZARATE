#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# PASO 00 - DESCARGA AUTOMATIZADA DE DENGUE DESDE NCBI
# ============================================================
#
# Serotipos:
#   DENV-1 : taxid 11053
#   DENV-2 : taxid 11060
#   DENV-3 : taxid 11069
#   DENV-4 : taxid 11070
#
# Filtros:
#   Host         : Homo sapiens
#   Completeness : Complete
#   Release date : FECHA_INICIO -> ayer
#
# Salidas principales:
#
#   NCBI_dengue.fasta
#   NCBI_metadata_step0.tsv
#   NCBI_download_report.txt
#
# El FASTA final contiene headers:
#
#   >ACCESSION
#
# El metadata conserva las 24 columnas requeridas antes
# de entrar al Paso 01 de curación.
# ============================================================


# ------------------------------------------------------------
# 1. LOCALIZAR LA RAÍZ DEL PROYECTO
# ------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"


# ------------------------------------------------------------
# 2. DIRECTORIOS
# ------------------------------------------------------------

OUTPUT_DIR="$PROJECT_ROOT/Data/Genomica/NCBI/00_DOWNLOAD_SEQ"

mkdir -p "$OUTPUT_DIR"

TMP_DIR="$OUTPUT_DIR/tmp"

rm -rf "$TMP_DIR"
mkdir -p "$TMP_DIR"


# ------------------------------------------------------------
# 3. ARCHIVOS DE SALIDA
# ------------------------------------------------------------

ACCESSIONS_FILE="$TMP_DIR/accessions.txt"

ZIP_FILE="$TMP_DIR/ncbi_dataset.zip"

EXTRACT_DIR="$TMP_DIR/ncbi_dataset"

FASTA_ORIGINAL="$TMP_DIR/genomic_original.fasta"

FASTA_FINAL="$OUTPUT_DIR/NCBI_dengue.fasta"

METADATA_FINAL="$OUTPUT_DIR/NCBI_metadata_step0.tsv"

REPORT_FILE="$OUTPUT_DIR/NCBI_download_report.txt"


# ------------------------------------------------------------
# 4. INTERVALO DE DESCARGA
# ------------------------------------------------------------

FECHA_INICIO="2026-08-26"

# Fecha de corte = ayer.
# Python mantiene compatibilidad entre macOS y Linux.

FECHA_FIN=$(python -c \
'from datetime import date, timedelta; print((date.today() - timedelta(days=1)).isoformat())')


# ------------------------------------------------------------
# 5. COMPROBAR DEPENDENCIAS
# ------------------------------------------------------------

for cmd in datasets jq python unzip awk grep sort wc
do

    if ! command -v "$cmd" >/dev/null 2>&1
    then
        echo "ERROR: no se encontró el comando: $cmd"
        exit 1
    fi

done


# ------------------------------------------------------------
# 6. REPORTE INICIAL
# ------------------------------------------------------------

echo "============================================================"
echo " NCBI DENGUE - PASO 00: DESCARGA AUTOMATIZADA"
echo "============================================================"
echo ""
echo "Proyecto      : $PROJECT_ROOT"
echo "Salida        : $OUTPUT_DIR"
echo "Release date  : $FECHA_INICIO -> $FECHA_FIN"
echo ""
echo "Filtros:"
echo "  Host         : Homo sapiens"
echo "  Completeness : Complete"
echo ""
echo "------------------------------------------------------------"

TOTAL=0


# ------------------------------------------------------------
# 7. CONSULTAR NCBI POR SEROTIPO
# ------------------------------------------------------------

for item in \
    "DENV-1:11053" \
    "DENV-2:11060" \
    "DENV-3:11069" \
    "DENV-4:11070"
do

    SEROTIPO="${item%%:*}"
    TAXID="${item##*:}"

    echo ""
    echo "Consultando $SEROTIPO (taxid $TAXID)..."

    OUTPUT_FILE="$OUTPUT_DIR/${SEROTIPO}_metadata.jsonl"

    datasets summary virus genome taxon "$TAXID" \
        --host "Homo sapiens" \
        --complete-only \
        --released-after "$FECHA_INICIO" \
        --as-json-lines \
    | jq -c \
        --arg fecha_fin "$FECHA_FIN" \
        'select(.release_date[0:10] <= $fecha_fin)' \
    > "$OUTPUT_FILE"

    N=$(wc -l < "$OUTPUT_FILE" | tr -d ' ')

    printf "  Registros encontrados: %d\n" "$N"

    TOTAL=$((TOTAL + N))

done


# ------------------------------------------------------------
# 8. COMBINAR LOS CUATRO JSONL
# ------------------------------------------------------------

COMBINED_JSONL="$TMP_DIR/NCBI_metadata_combined.jsonl"

cat \
    "$OUTPUT_DIR/DENV-1_metadata.jsonl" \
    "$OUTPUT_DIR/DENV-2_metadata.jsonl" \
    "$OUTPUT_DIR/DENV-3_metadata.jsonl" \
    "$OUTPUT_DIR/DENV-4_metadata.jsonl" \
    > "$COMBINED_JSONL"


TOTAL_COMBINED=$(wc -l < "$COMBINED_JSONL" | tr -d ' ')


echo ""
echo "Registros combinados: $TOTAL_COMBINED"


# ------------------------------------------------------------
# 9. EXTRAER ACCESSIONS ÚNICOS
# ------------------------------------------------------------

jq -r '.accession // empty' "$COMBINED_JSONL" \
    | sort -u \
    > "$ACCESSIONS_FILE"


TOTAL_ACCESSIONS=$(wc -l < "$ACCESSIONS_FILE" | tr -d ' ')


echo "Accessions únicos  : $TOTAL_ACCESSIONS"


# ------------------------------------------------------------
# 10. VALIDAR REGISTROS VS ACCESSIONS
# ------------------------------------------------------------

if [ "$TOTAL_COMBINED" -ne "$TOTAL_ACCESSIONS" ]
then

    echo ""
    echo "ERROR:"
    echo "El número de registros no coincide con los accessions únicos."
    echo ""
    echo "Registros  : $TOTAL_COMBINED"
    echo "Accessions : $TOTAL_ACCESSIONS"
    echo ""

    exit 1

fi


echo "Validación registros/accessions: OK"


# ------------------------------------------------------------
# 11. DESCARGAR LOS GENOMAS
# ------------------------------------------------------------

echo ""
echo "Descargando $TOTAL_ACCESSIONS genomas..."

datasets download virus genome accession \
    --inputfile "$ACCESSIONS_FILE" \
    --include genome \
    --filename "$ZIP_FILE"


# ------------------------------------------------------------
# 12. EXTRAER DATASET
# ------------------------------------------------------------

mkdir -p "$EXTRACT_DIR"

unzip -q "$ZIP_FILE" \
    -d "$EXTRACT_DIR"


DATA_DIR="$EXTRACT_DIR/ncbi_dataset/data"

DATA_REPORT="$DATA_DIR/data_report.jsonl"

GENOMIC_FNA="$DATA_DIR/genomic.fna"


# ------------------------------------------------------------
# 13. COMPROBAR ARCHIVOS DESCARGADOS
# ------------------------------------------------------------

if [ ! -f "$GENOMIC_FNA" ]
then
    echo "ERROR: no se encontró genomic.fna"
    exit 1
fi


if [ ! -f "$DATA_REPORT" ]
then
    echo "ERROR: no se encontró data_report.jsonl"
    exit 1
fi


cp "$GENOMIC_FNA" "$FASTA_ORIGINAL"


# ------------------------------------------------------------
# 14. VALIDAR NÚMERO DE SECUENCIAS
# ------------------------------------------------------------

TOTAL_FASTA=$(grep -c '^>' "$FASTA_ORIGINAL")


echo ""
echo "Secuencias descargadas: $TOTAL_FASTA"


if [ "$TOTAL_ACCESSIONS" -ne "$TOTAL_FASTA" ]
then

    echo ""
    echo "ERROR:"
    echo "El número de accessions solicitados no coincide"
    echo "con el número de secuencias descargadas."
    echo ""
    echo "Accessions solicitados : $TOTAL_ACCESSIONS"
    echo "Secuencias descargadas : $TOTAL_FASTA"
    echo ""

    exit 1

fi


echo "Validación accessions/FASTA: OK"


# ------------------------------------------------------------
# 15. GENERAR FASTA FINAL
# ------------------------------------------------------------
#
# Convierte:
#
# >OZ569958.1 dengue virus type 1 isolate ...
#
# en:
#
# >OZ569958.1
#
# ------------------------------------------------------------

awk '
    /^>/ {
        split($0, a, " ")
        print a[1]
        next
    }

    {
        print
    }
' "$FASTA_ORIGINAL" \
> "$FASTA_FINAL"


# ------------------------------------------------------------
# 16. VALIDAR FASTA FINAL
# ------------------------------------------------------------

TOTAL_FASTA_FINAL=$(grep -c '^>' "$FASTA_FINAL")


if [ "$TOTAL_FASTA_FINAL" -ne "$TOTAL_ACCESSIONS" ]
then

    echo "ERROR: se perdieron secuencias al limpiar los headers."
    exit 1

fi


echo "FASTA final            : $TOTAL_FASTA_FINAL secuencias"


# ------------------------------------------------------------
# 17. EXTRAER GenBank_Title DESDE EL FASTA ORIGINAL
# ------------------------------------------------------------

HEADER_TSV="$TMP_DIR/fasta_headers.tsv"

awk '
    /^>/ {

        header = substr($0, 2)

        accession = header
        sub(/ .*/, "", accession)

        title = header
        sub(/^[^ ]+ /, "", title)

        print accession "\t" title
    }
' "$FASTA_ORIGINAL" \
> "$HEADER_TSV"


# ------------------------------------------------------------
# 18. GENERAR METADATA DE 24 COLUMNAS
# ------------------------------------------------------------
#
# Algunas columnas pueden permanecer vacías cuando NCBI
# no proporciona ese campo.
#
# Genotype NO se infiere a partir del serotipo.
# ------------------------------------------------------------

python - "$DATA_REPORT" "$HEADER_TSV" "$METADATA_FINAL" <<'PY'

import csv
import json
import sys
from pathlib import Path


data_report = Path(sys.argv[1])
header_file = Path(sys.argv[2])
output_file = Path(sys.argv[3])


# ----------------------------------------------------------
# Headers originales del FASTA
# ----------------------------------------------------------

genbank_titles = {}

with header_file.open(
    "r",
    encoding="utf-8"
) as handle:

    for line in handle:

        line = line.rstrip("\n")

        if not line:
            continue

        parts = line.split("\t", 1)

        accession = parts[0]

        title = (
            parts[1]
            if len(parts) > 1
            else ""
        )

        genbank_titles[accession] = title


# ----------------------------------------------------------
# Columnas definitivas
# ----------------------------------------------------------

columns = [
    "Accession",
    "Assembly",
    "SRA_Accession",
    "BioSample",
    "BioProject",
    "Organism_Name",
    "Species",
    "Genus",
    "Family",
    "Genotype",
    "Isolate",
    "Segment",
    "GenBank_Title",
    "Length",
    "Nuc_Completeness",
    "Geo_Location",
    "Country",
    "USA",
    "Host",
    "Tissue_Specimen_Source",
    "Submitters",
    "Collection_Date",
    "Release_Date",
    "Molecule_type",
]


# ----------------------------------------------------------
# Funciones auxiliares
# ----------------------------------------------------------

def first(value):

    if value is None:
        return ""

    if isinstance(value, list):
        return value[0] if value else ""

    return value


def nested(data, *keys):

    value = data

    for key in keys:

        if not isinstance(value, dict):
            return ""

        value = value.get(key)

        if value is None:
            return ""

    return value


def get_first(record, paths):

    for path in paths:

        value = nested(record, *path)

        if value not in (
            None,
            "",
            [],
            {}
        ):
            return first(value)

    return ""


def format_submitters(value):

    if not value:
        return ""

    if isinstance(value, str):
        return value

    if isinstance(value, list):

        names = []

        for item in value:

            if isinstance(item, str):
                names.append(item)

            elif isinstance(item, dict):

                name = (
                    item.get("name")
                    or item.get("full_name")
                    or item.get("fullName")
                    or ""
                )

                if name:
                    names.append(name)

        return ", ".join(names)

    return str(value)


# ----------------------------------------------------------
# Leer reporte de NCBI
# ----------------------------------------------------------

rows = []

with data_report.open(
    "r",
    encoding="utf-8"
) as handle:

    for line in handle:

        if not line.strip():
            continue

        record = json.loads(line)

        accession = str(
            record.get("accession", "")
        )


        # --------------------------------------------------
        # Taxonomía
        # --------------------------------------------------

        organism_name = get_first(
            record,
            [
                ("organism", "organism_name"),
                ("organism", "organismName"),
                ("organism_name",),
            ]
        )

        species = get_first(
            record,
            [
                ("taxonomy", "species"),
                ("virus", "species"),
                ("species",),
            ]
        )

        genus = get_first(
            record,
            [
                ("taxonomy", "genus"),
                ("virus", "genus"),
                ("genus",),
            ]
        )

        family = get_first(
            record,
            [
                ("taxonomy", "family"),
                ("virus", "family"),
                ("family",),
            ]
        )


        # --------------------------------------------------
        # Genotype
        # --------------------------------------------------
        #
        # Sólo se utiliza si existe explícitamente.
        # NO se infiere del serotipo.
        # --------------------------------------------------

        genotype = get_first(
            record,
            [
                ("genotype",),
                ("virus", "genotype"),
            ]
        )


        # --------------------------------------------------
        # Identificadores
        # --------------------------------------------------

        assembly = get_first(
            record,
            [
                ("assembly",),
                ("assembly_accession",),
            ]
        )

        sra = get_first(
            record,
            [
                ("sra_accession",),
                ("sraAccessions",),
            ]
        )

        biosample = get_first(
            record,
            [
                ("biosample",),
                ("biosample_accession",),
            ]
        )

        bioproject = get_first(
            record,
            [
                ("bioproject",),
                ("bioproject_accession",),
            ]
        )


        # --------------------------------------------------
        # Información del aislamiento
        # --------------------------------------------------

        isolate = get_first(
            record,
            [
                ("isolate",),
                ("virus", "isolate"),
            ]
        )

        segment = get_first(
            record,
            [
                ("segment",),
                ("virus", "segment"),
            ]
        )


        # --------------------------------------------------
        # Secuencia
        # --------------------------------------------------

        length = get_first(
            record,
            [
                ("length",),
                ("sequence_length",),
                ("sequenceLength",),
            ]
        )

        completeness = get_first(
            record,
            [
                ("nucleotide_completeness",),
                ("nucleotideCompleteness",),
                ("completeness",),
            ]
        )


        # --------------------------------------------------
        # Geografía
        # --------------------------------------------------

        geo_location = get_first(
            record,
            [
                ("geo_location",),
                ("geoLocation",),
                ("location", "geographic_location"),
            ]
        )

        country = get_first(
            record,
            [
                ("country",),
                ("location", "country"),
            ]
        )

        usa = get_first(
            record,
            [
                ("usa_state",),
                ("usaState",),
            ]
        )


        # --------------------------------------------------
        # Muestra
        # --------------------------------------------------

        host = get_first(
            record,
            [
                ("host", "sci_name"),
                ("host", "sciName"),
                ("host",),
            ]
        )

        tissue = get_first(
            record,
            [
                ("tissue_specimen_source",),
                ("tissueSpecimenSource",),
                ("isolation_source",),
            ]
        )


        # --------------------------------------------------
        # Submitters
        # --------------------------------------------------

        submitters_raw = (
            record.get("submitters")
            or record.get("authors")
            or []
        )

        submitters = format_submitters(
            submitters_raw
        )


        # --------------------------------------------------
        # Fechas
        # --------------------------------------------------

        collection_date = get_first(
            record,
            [
                ("collection_date",),
                ("collectionDate",),
            ]
        )

        release_date = get_first(
            record,
            [
                ("release_date",),
                ("releaseDate",),
            ]
        )


        # --------------------------------------------------
        # Molecule type
        # --------------------------------------------------

        molecule_type = get_first(
            record,
            [
                ("molecule_type",),
                ("moleculeType",),
            ]
        )


        # --------------------------------------------------
        # GenBank Title
        # --------------------------------------------------

        genbank_title = genbank_titles.get(
            accession,
            ""
        )


        # --------------------------------------------------
        # Construir fila
        # --------------------------------------------------

        row = {
            "Accession": accession,
            "Assembly": assembly,
            "SRA_Accession": sra,
            "BioSample": biosample,
            "BioProject": bioproject,
            "Organism_Name": organism_name,
            "Species": species,
            "Genus": genus,
            "Family": family,
            "Genotype": genotype,
            "Isolate": isolate,
            "Segment": segment,
            "GenBank_Title": genbank_title,
            "Length": length,
            "Nuc_Completeness": completeness,
            "Geo_Location": geo_location,
            "Country": country,
            "USA": usa,
            "Host": host,
            "Tissue_Specimen_Source": tissue,
            "Submitters": submitters,
            "Collection_Date": collection_date,
            "Release_Date": release_date,
            "Molecule_type": molecule_type,
        }

        rows.append(row)


# ----------------------------------------------------------
# Ordenar por accession
# ----------------------------------------------------------

rows.sort(
    key=lambda x: x["Accession"]
)


# ----------------------------------------------------------
# Guardar TSV
# ----------------------------------------------------------

with output_file.open(
    "w",
    encoding="utf-8",
    newline=""
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=columns,
        delimiter="\t",
        extrasaction="ignore"
    )

    writer.writeheader()
    writer.writerows(rows)


print(
    f"Metadata generado: "
    f"{len(rows)} registros"
)

PY


# ------------------------------------------------------------
# 19. VALIDAR METADATA
# ------------------------------------------------------------

TOTAL_METADATA=$(
    awk 'NR > 1 {n++} END {print n+0}' \
        "$METADATA_FINAL"
)


echo "Registros metadata      : $TOTAL_METADATA"


if [ "$TOTAL_METADATA" -ne "$TOTAL_ACCESSIONS" ]
then

    echo ""
    echo "ERROR:"
    echo "El metadata no contiene el mismo número de registros."
    echo ""
    echo "Accessions : $TOTAL_ACCESSIONS"
    echo "Metadata   : $TOTAL_METADATA"
    echo ""

    exit 1

fi


# ------------------------------------------------------------
# 20. GENERAR REPORTE
# ------------------------------------------------------------

{
    echo "============================================================"
    echo " REPORTE PASO 00 - DESCARGA NCBI DENGUE"
    echo "============================================================"
    echo ""
    echo "Fecha inicial             : $FECHA_INICIO"
    echo "Fecha final               : $FECHA_FIN"
    echo ""
    echo "Filtros:"
    echo "  Host                     : Homo sapiens"
    echo "  Completeness             : Complete"
    echo ""
    echo "DENV-1                     : $(wc -l < "$OUTPUT_DIR/DENV-1_metadata.jsonl" | tr -d ' ')"
    echo "DENV-2                     : $(wc -l < "$OUTPUT_DIR/DENV-2_metadata.jsonl" | tr -d ' ')"
    echo "DENV-3                     : $(wc -l < "$OUTPUT_DIR/DENV-3_metadata.jsonl" | tr -d ' ')"
    echo "DENV-4                     : $(wc -l < "$OUTPUT_DIR/DENV-4_metadata.jsonl" | tr -d ' ')"
    echo ""
    echo "Registros seleccionados    : $TOTAL_COMBINED"
    echo "Accessions únicos          : $TOTAL_ACCESSIONS"
    echo "Secuencias descargadas     : $TOTAL_FASTA"
    echo "Secuencias FASTA final     : $TOTAL_FASTA_FINAL"
    echo "Registros metadata final   : $TOTAL_METADATA"
    echo ""
    echo "FASTA:"
    echo "$FASTA_FINAL"
    echo ""
    echo "Metadata:"
    echo "$METADATA_FINAL"
    echo ""
    echo "Validación final           : OK"
    echo "============================================================"

} > "$REPORT_FILE"


# ------------------------------------------------------------
# 21. RESUMEN FINAL
# ------------------------------------------------------------

echo ""
echo "============================================================"
echo " PASO 00 FINALIZADO"
echo "============================================================"
echo ""
printf "%-20s %6d\n" "DENV-1" \
    "$(wc -l < "$OUTPUT_DIR/DENV-1_metadata.jsonl" | tr -d ' ')"

printf "%-20s %6d\n" "DENV-2" \
    "$(wc -l < "$OUTPUT_DIR/DENV-2_metadata.jsonl" | tr -d ' ')"

printf "%-20s %6d\n" "DENV-3" \
    "$(wc -l < "$OUTPUT_DIR/DENV-3_metadata.jsonl" | tr -d ' ')"

printf "%-20s %6d\n" "DENV-4" \
    "$(wc -l < "$OUTPUT_DIR/DENV-4_metadata.jsonl" | tr -d ' ')"

echo "------------------------------------------------------------"

printf "%-20s %6d\n" "TOTAL" "$TOTAL_ACCESSIONS"

echo ""
echo "FASTA:"
echo "  $FASTA_FINAL"

echo ""
echo "Metadata:"
echo "  $METADATA_FINAL"

echo ""
echo "Reporte:"
echo "  $REPORT_FILE"

echo ""
echo "Validaciones:"
echo "  Registros = accessions : OK"
echo "  Accessions = FASTA     : OK"
echo "  FASTA final            : OK"
echo "  Accessions = metadata  : OK"

echo ""
echo "============================================================"