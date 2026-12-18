#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# 02_run_nextclade_gisaid_dengue.sh
# ------------------------------------------------------------------------------
# Ejecuta Nextclade por separado para DENV1, DENV2, DENV3 y DENV4 sobre las
# secuencias curadas de GISAID.
#
# Utiliza los datasets comunitarios:
#   community/v-gen-lab/dengue/denv1
#   community/v-gen-lab/dengue/denv2
#   community/v-gen-lab/dengue/denv3
#   community/v-gen-lab/dengue/denv4
#
# ENTRADA:
#   Carpeta que contiene:
#     GISAID_denv1.fasta
#     GISAID_denv2.fasta
#     GISAID_denv3.fasta
#     GISAID_denv4.fasta
#
# SALIDA:
#   Carpeta donde se crearán:
#     datasets/
#     results/
#     reports/
#
# USO:
#   bash 02_run_nextclade_gisaid_dengue.sh <INPUT_FASTA_DIR> <OUTPUT_DIR>
#
# EJEMPLO:
#  bash Code/Curacion/02_run_nextclade_gisaid_dengue.sh \
# Data/Genomica/GISAID/01_CURATION/fasta \
#  Data/Genomica/GISAID/02_NEXTCLADE
# ==============================================================================


# ==============================================================================
# INPUT / OUTPUT
# ==============================================================================

if [[ "$#" -ne 2 ]]; then
    echo "ERROR: Se requieren dos argumentos."
    echo ""
    echo "Uso:"
    echo "  bash $0 <INPUT_FASTA_DIR> <OUTPUT_DIR>"
    echo ""
    echo "Ejemplo:"
    echo "  bash $0 Data/Genomica/GISAID/01_CURATION/fasta Data/Genomica/GISAID/02_NEXTCLADE"
    exit 1
fi

# Carpeta que contiene los FASTA curados por serotipo
INPUT_FASTA_DIR="$1"

# Carpeta raíz donde se guardarán los resultados de Nextclade
OUTPUT_BASE_DIR="$2"

# Subdirectorios de salida
DATASET_ROOT="${OUTPUT_BASE_DIR}/datasets"
RESULT_ROOT="${OUTPUT_BASE_DIR}/results"
REPORT_DIR="${OUTPUT_BASE_DIR}/reports"

mkdir -p "${DATASET_ROOT}" "${RESULT_ROOT}" "${REPORT_DIR}"

REPORT_FILE="${REPORT_DIR}/GISAID_nextclade_step2_report.txt"


# ==============================================================================
# VERIFICAR NEXTCLADE
# ==============================================================================

command -v nextclade >/dev/null 2>&1 || {
    echo "ERROR: nextclade no está disponible. Activa el entorno conda dengue_curation."
    exit 1
}

NEXTCLADE_VERSION="$(nextclade --version)"

echo "Nextclade: ${NEXTCLADE_VERSION}"
echo "Entrada:   ${INPUT_FASTA_DIR}"
echo "Salida:    ${OUTPUT_BASE_DIR}"
echo


# ==============================================================================
# EJECUTAR NEXTCLADE POR SEROTIPO
# ==============================================================================
# ==============================================================================
# INICIALIZAR REPORTE
# ==============================================================================

{
    echo "============================================================================="
    echo "REPORTE ETAPA 02 - NEXTCLADE GISAID DENGUE"
    echo "============================================================================="
    echo
    echo "Fecha de ejecución: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "Nextclade: ${NEXTCLADE_VERSION}"
    echo
    echo "Directorio de entrada:"
    echo "  ${INPUT_FASTA_DIR}"
    echo
    echo "Directorio de salida:"
    echo "  ${OUTPUT_BASE_DIR}"
    echo
} > "${REPORT_FILE}"

for SER in denv1 denv2 denv3 denv4
do
    echo "======================================================================"
    echo "Procesando ${SER}"
    echo "======================================================================"

    INPUT_FASTA="${INPUT_FASTA_DIR}/GISAID_${SER}.fasta"
    DATASET_DIR="${DATASET_ROOT}/${SER}"
    OUT_DIR="${RESULT_ROOT}/${SER}"

    mkdir -p "${DATASET_DIR}" "${OUT_DIR}/translations"

    if [[ ! -s "${INPUT_FASTA}" ]]; then
        echo "ADVERTENCIA: FASTA vacío o inexistente: ${INPUT_FASTA}"
        continue
    fi

    # Número de secuencias de entrada
    INPUT_COUNT=$(grep -c '^>' "${INPUT_FASTA}")

    # Descargar dataset solo si no existe ya localmente.
    if [[ ! -f "${DATASET_DIR}/pathogen.json" ]]; then
        echo "Descargando dataset Nextclade para ${SER}..."

        nextclade dataset get \
            --name "community/v-gen-lab/dengue/${SER}" \
            --output-dir "${DATASET_DIR}"
    else
        echo "Dataset local existente; se reutiliza: ${DATASET_DIR}"
    fi

    # Ejecutar Nextclade
    nextclade run \
        --input-dataset "${DATASET_DIR}" \
        --output-tsv "${OUT_DIR}/nextclade.tsv" \
        --output-fasta "${OUT_DIR}/aligned.fasta" \
        --output-translations "${OUT_DIR}/translations/{cds}.fasta" \
        "${INPUT_FASTA}"

    # Número de secuencias analizadas por Nextclade
    NEXTCLADE_COUNT=$(( $(wc -l < "${OUT_DIR}/nextclade.tsv") - 1 ))
    NOT_ANALYZED_COUNT=$(( INPUT_COUNT - NEXTCLADE_COUNT ))

# Tag del dataset utilizado
DATASET_TAG=$(python -c "
import json
with open('${DATASET_DIR}/pathogen.json') as f:
    d = json.load(f)
print(d.get('version', {}).get('tag', 'NA'))
")

# Accesión de referencia
REFERENCE_ACCESSION=$(python -c "
import json
with open('${DATASET_DIR}/pathogen.json') as f:
    d = json.load(f)
print(d.get('attributes', {}).get('reference accession', 'NA'))
")


QC_SUMMARY=$(python - "${OUT_DIR}/nextclade.tsv" <<'PY'
import sys
import csv
from collections import Counter

path = sys.argv[1]

with open(path, encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    rows = list(reader)

status = Counter(
    (r.get("qc.overallStatus") or "NA").strip() or "NA"
    for r in rows
)

scores = []
coverages = []

total_missing = 0
sequences_with_missing = 0
total_frameshifts = 0
total_stop_codons = 0
failed_cds = 0
warnings = 0
errors = 0

for r in rows:

    try:
        scores.append(float(r["qc.overallScore"]))
    except (ValueError, TypeError, KeyError):
        pass

    try:
        coverages.append(float(r["coverage"]))
    except (ValueError, TypeError, KeyError):
        pass

    try:
        missing = int(float(r["totalMissing"]))
        total_missing += missing

        if missing > 0:
            sequences_with_missing += 1

    except (ValueError, TypeError, KeyError):
        pass

    try:
        total_frameshifts += int(float(r["totalFrameShifts"]))
    except (ValueError, TypeError, KeyError):
        pass

    try:
        total_stop_codons += int(float(r["qc.stopCodons.totalStopCodons"]))
    except (ValueError, TypeError, KeyError):
        pass

    if (r.get("failedCdses") or "").strip():
        failed_cds += 1

    if (r.get("warnings") or "").strip():
        warnings += 1

    if (r.get("errors") or "").strip():
        errors += 1

print(f"QC good:                       {status.get('good', 0)}")
print(f"QC mediocre:                   {status.get('mediocre', 0)}")
print(f"QC bad:                        {status.get('bad', 0)}")

other = sum(
    n for s, n in status.items()
    if s not in {"good", "mediocre", "bad"}
)
print(f"QC otro/NA:                    {other}")

if scores:
    print(f"QC score promedio:             {sum(scores)/len(scores):.2f}")

if coverages:
    print(f"Cobertura promedio:            {sum(coverages)/len(coverages):.4f}")

print(f"Nucleótidos faltantes (total): {total_missing}")

if rows:
    print(
        f"Nt faltantes promedio/genoma:  "
        f"{total_missing / len(rows):.2f}"
    )

print(f"Frameshifts (total):           {total_frameshifts}")
print(f"Stop codons (total):           {total_stop_codons}")
print(f"Secuencias con CDS fallidos:   {failed_cds}")
print(f"Secuencias con warnings:       {warnings}")
print(f"Secuencias con errors:         {errors}")
PY
    )
    
    {
    echo "-----------------------------------------------------------------------------"
    echo "$(printf '%s' "${SER}" | tr '[:lower:]' '[:upper:]')"
    echo "-----------------------------------------------------------------------------"
    echo "FASTA de entrada:              ${INPUT_FASTA}"
    echo "Secuencias de entrada:         ${INPUT_COUNT}"
    echo "Secuencias analizadas:         ${NEXTCLADE_COUNT}"
    echo "Secuencias no analizadas:      ${NOT_ANALYZED_COUNT}"
    echo "Dataset:                       community/v-gen-lab/dengue/${SER}"
    echo "Dataset tag:                   ${DATASET_TAG}"
    echo "Referencia:                    ${REFERENCE_ACCESSION}"
    echo "Resultado TSV:                 ${OUT_DIR}/nextclade.tsv"
    echo "Alineamiento:                  ${OUT_DIR}/aligned.fasta"
    echo "Traducciones:                  ${OUT_DIR}/translations/"
    echo
    echo "Resumen QC:"
    echo "${QC_SUMMARY}"
} >> "${REPORT_FILE}"
done

# ==============================================================================
# RESUMEN GLOBAL
# ==============================================================================

python - "${RESULT_ROOT}" >> "${REPORT_FILE}" <<'PY'
import sys
import csv
from pathlib import Path
from collections import Counter

results_dir = Path(sys.argv[1])

total_sequences = 0
status = Counter()
frameshifts = 0
stop_codons = 0
failed_cds = 0
warnings = 0
errors = 0

for serotype in ("denv1", "denv2", "denv3", "denv4"):

    path = results_dir / serotype / "nextclade.tsv"

    if not path.exists():
        continue

    with path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:

            total_sequences += 1

            qc_status = (
                row.get("qc.overallStatus") or "NA"
            ).strip() or "NA"

            status[qc_status] += 1

            try:
                frameshifts += int(float(row["totalFrameShifts"]))
            except (ValueError, TypeError, KeyError):
                pass

            try:
                stop_codons += int(
                    float(row["qc.stopCodons.totalStopCodons"])
                )
            except (ValueError, TypeError, KeyError):
                pass

            if (row.get("failedCdses") or "").strip():
                failed_cds += 1

            if (row.get("warnings") or "").strip():
                warnings += 1

            if (row.get("errors") or "").strip():
                errors += 1

other = sum(
    n for s, n in status.items()
    if s not in {"good", "mediocre", "bad"}
)

print()
print("=" * 77)
print("RESUMEN GLOBAL - DENV1 A DENV4")
print("=" * 77)
print()
print(f"Secuencias analizadas:          {total_sequences}")
print()
print(f"QC good:                        {status.get('good', 0)}")
print(f"QC mediocre:                    {status.get('mediocre', 0)}")
print(f"QC bad:                         {status.get('bad', 0)}")
print(f"QC otro/NA:                     {other}")
print()
print(f"Frameshifts (total):            {frameshifts}")
print(f"Stop codons (total):            {stop_codons}")
print(f"Secuencias con CDS fallidos:    {failed_cds}")
print(f"Secuencias con warnings:        {warnings}")
print(f"Secuencias con errors:          {errors}")
PY

# ==============================================================================
# FINAL
# ==============================================================================

echo "NEXTCLADE COMPLETADO"
echo "Resultados: ${RESULT_ROOT}"