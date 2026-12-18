#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# 02_run_nextclade_ncbi_dengue.sh
# ------------------------------------------------------------------------------
# Ejecuta Nextclade por separado para DENV1, DENV2, DENV3 y DENV4 usando los
# mismos datasets comunitarios que usa actualmente el workflow de dengue de
# Nextstrain: community/v-gen-lab/dengue/denvX
#
# REQUISITO:
#   Haber ejecutado antes 01_curate_ncbi_dengue.py.
#
# ENTRADA:
#   Carpeta que contiene:
#     NCBI_denv1.fasta
#     NCBI_denv2.fasta
#     NCBI_denv3.fasta
#     NCBI_denv4.fasta
#
# SALIDA:
#   Carpeta donde se crearán:
#     datasets/
#     results/
#     reports/
#
# USO:
#   bash 02_run_nextclade_ncbi_dengue.sh <INPUT_FASTA_DIR> <OUTPUT_DIR>
#
# EJEMPLO:
#   bash Code/Curacion/02_run_nextclade_ncbi_dengue.sh \
#     Data/Genomica/NCBI/01_CURATION/fasta \
#     Data/Genomica/NCBI/02_NEXTCLADE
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
  echo "  bash $0 Data/Genomica/NCBI/01_CURATION/fasta Data/Genomica/NCBI/02_NEXTCLADE"
  exit 1
fi

# Carpeta que contiene los FASTA curados por serotipo
INPUT_FASTA_DIR="$1"

# Carpeta raíz donde se guardarán los resultados de este paso
OUTPUT_BASE_DIR="$2"

# Subdirectorios de salida
DATASET_DIR="${OUTPUT_BASE_DIR}/datasets"
OUTPUT_DIR="${OUTPUT_BASE_DIR}/results"
REPORT_DIR="${OUTPUT_BASE_DIR}/reports"
mkdir -p "${DATASET_DIR}" "${OUTPUT_DIR}" "${REPORT_DIR}"
# Reporte de la etapa 02
REPORT_FILE="${REPORT_DIR}/NCBI_nextclade_step2_report.txt"


# Verificar que Nextclade esté instalado en el entorno activo.
command -v nextclade >/dev/null 2>&1 || {
  echo "ERROR: nextclade no está disponible. Activa el entorno conda dengue_curation."
  exit 1
}

NEXTCLADE_VERSION="$(nextclade --version)"

echo "Nextclade: ${NEXTCLADE_VERSION}"

# ==============================================================================
# INICIALIZAR REPORTE
# ==============================================================================

{
  echo "============================================================================="
  echo "REPORTE ETAPA 02 - NEXTCLADE NCBI DENGUE"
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

for S in 1 2 3 4; do
  SEROTYPE="denv${S}"
  INPUT_FASTA="${INPUT_FASTA_DIR}/NCBI_${SEROTYPE}.fasta"
  DATASET="${DATASET_DIR}/${SEROTYPE}"
  OUT="${OUTPUT_DIR}/${SEROTYPE}"

  if [[ ! -s "${INPUT_FASTA}" ]]; then
    echo "ERROR: No existe o está vacío: ${INPUT_FASTA}"
    exit 1
  fi

  # Número de secuencias de entrada
  INPUT_COUNT=$(grep -c '^>' "${INPUT_FASTA}")

  mkdir -p "${OUT}/translations"

  echo ""
  echo "======================================================================"
  echo "Procesando ${SEROTYPE}"
  echo "======================================================================"

  # --------------------------------------------------------------------------
  # 1) Descargar y guardar localmente el dataset de Nextclade.
  # Guardarlo es importante para reproducibilidad: pathogen.json contiene
  # la versión/tag del dataset que se utilizó.
  # --------------------------------------------------------------------------
  if [[ -f "${DATASET}/pathogen.json" ]]; then
    echo "Dataset ya descargado; se reutiliza para mantener reproducibilidad: ${DATASET}"
  else
    nextclade dataset get \
      --name "community/v-gen-lab/dengue/${SEROTYPE}" \
      --output-dir "${DATASET}"
  fi

  # --------------------------------------------------------------------------
  # 2) Ejecutar Nextclade.
  # Salidas explícitas:
  #   nextclade.tsv      -> clado/linaje, QC, cobertura, mutaciones, etc.
  #   aligned.fasta      -> alineamiento nucleotídico
  #   translations/*.fasta -> proteínas alineadas por CDS; se usarán para
  #                           calcular cobertura por gen como hace Nextstrain.
  # --------------------------------------------------------------------------
  nextclade run \
    --input-dataset "${DATASET}" \
    --output-tsv "${OUT}/nextclade.tsv" \
    --output-fasta "${OUT}/aligned.fasta" \
    --output-translations "${OUT}/translations/{cds}.fasta" \
    "${INPUT_FASTA}"

  # Número de secuencias reportadas por Nextclade.
  # Se resta la cabecera del TSV.
  NEXTCLADE_COUNT=$(( $(wc -l < "${OUT}/nextclade.tsv") - 1 ))
  # Número de secuencias que Nextclade no pudo incluir en los resultados
  NOT_ANALYZED_COUNT=$(( INPUT_COUNT - NEXTCLADE_COUNT ))

  # ----------------------------------------------------------------------
# Resumen de QC de Nextclade
# ----------------------------------------------------------------------

QC_SUMMARY=$(python - "${OUT}/nextclade.tsv" <<'PY'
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
print(f"Secuencias con nt faltantes:   {sequences_with_missing}")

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

  DATASET_TAG=$(python -c "
import json
with open('${DATASET}/pathogen.json') as f:
    d = json.load(f)
print(d.get('version', {}).get('tag', 'NA'))
")  
REFERENCE_ACCESSION=$(python -c "
import json
with open('${DATASET}/pathogen.json') as f:
    d = json.load(f)
print(d.get('attributes', {}).get('reference accession', 'NA'))
")
{
  echo
  echo "-----------------------------------------------------------------------------"
  echo "$(printf '%s' "${SEROTYPE}" | tr '[:lower:]' '[:upper:]')"
  echo "-----------------------------------------------------------------------------"
  echo "FASTA de entrada:              ${INPUT_FASTA}"
  echo "Secuencias de entrada:         ${INPUT_COUNT}"
  echo "Secuencias analizadas:         ${NEXTCLADE_COUNT}"
  echo "Secuencias no analizadas:      ${NOT_ANALYZED_COUNT}"
  echo "Dataset:                       community/v-gen-lab/dengue/${SEROTYPE}"
  echo "Dataset tag:                   ${DATASET_TAG}"
  echo "Referencia:                    ${REFERENCE_ACCESSION}"
  echo "Resultado TSV:                 ${OUT}/nextclade.tsv"
  echo "Alineamiento:                  ${OUT}/aligned.fasta"
  echo "Traducciones:                  ${OUT}/translations/"
  echo
  echo "Resumen QC:"
  echo "${QC_SUMMARY}"
} >> "${REPORT_FILE}"

done

# ==============================================================================
# RESUMEN GLOBAL
# ==============================================================================

python - "${OUTPUT_DIR}" >> "${REPORT_FILE}" <<'PY'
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

    with path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:

            total_sequences += 1

            qc_status = (
                row.get("qc.overallStatus") or "NA"
            ).strip() or "NA"

            status[qc_status] += 1

            try:
                frameshifts += int(
                    float(row["totalFrameShifts"])
                )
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

echo ""
echo "NEXTCLADE COMPLETADO"
echo "Resultados: ${OUTPUT_DIR}"
