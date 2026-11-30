#!/bin/bash
# Corrida completa de OncoGO-CRC con los crudos de PXD055218, datos y salidas en un disco externo.
#
#   bash scripts/corrida_nocturna.sh /Volumes/JANCODATA/OncoGO-CRC [carpeta-de-salidas]
#
# DATOS = $1: raíz con data/raw, metadata, external y results/certified (se escribe solo
#   para completar descargas: crudos que faltan y ficheros públicos de `make datos`).
# SALIDAS = $2 o <disco>/OncoGO-CRC-corrida-<fecha>: results/v3_7, demo y evidencias.
# Reanudable: cada paso terminado deja evidencias/.hecho/<paso>; al relanzar se salta.
# Variables: PARALELO (descargas simultáneas, 4), MARGEN_GB (10), SALTAR_DESCARGA=1.
set -u
export LC_ALL=C COPYFILE_DISABLE=1 TMPDIR="${TMPDIR:-/tmp}" PYTHONHASHSEED=0 OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=core.filemode GIT_CONFIG_VALUE_0=false
RAIZ="$(cd "$(dirname "$0")/.." && pwd)"
DATOS="${1:?uso: corrida_nocturna.sh <raíz de datos en el disco> [salidas]}"
DATOS="$(cd "$DATOS" && pwd)" || exit 2
DISCO="$(dirname "$DATOS")"
SALIDAS="${2:-$DISCO/OncoGO-CRC-corrida-$(date +%Y%m%d)}"
mkdir -p "$SALIDAS/evidencias/.hecho" || exit 2
SALIDAS="$(cd "$SALIDAS" && pwd)"
EV="$SALIDAS/evidencias"
CRUDOS="$DATOS/data/raw/plasma/pxd055218_raw"
URL="https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/06/PXD055218"
PARALELO="${PARALELO:-4}"; MARGEN_GB="${MARGEN_GB:-10}"
PY="$RAIZ/.venv/bin/python"
cd "$RAIZ" || exit 2
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S %Z')] $*" | tee -a "$EV/corrida.log"; }

# paso <nombre> <comando...>: log propio, código de salida y duración en pasos.tsv.
paso() {
  local n="$1"; shift
  if [ -f "$EV/.hecho/$n" ]; then log "salto $n (ya hecho)"; return 0; fi
  local t0 i0 rc; t0=$(date +%s); i0=$(date '+%Y-%m-%d %H:%M:%S %Z')
  log "inicio $n: $*"
  { echo "# $n  inicio $i0"; echo "# cmd: $*"; } > "$EV/$n.log"
  "$@" >> "$EV/$n.log" 2>&1; rc=$?
  local d=$(( $(date +%s) - t0 ))
  echo "# fin $(date '+%Y-%m-%d %H:%M:%S %Z') exit=$rc dur=${d}s" >> "$EV/$n.log"
  printf '%s\t%s\t%s\t%s\t%s\n' "$n" "$i0" "$rc" "$d" "$*" >> "$EV/pasos.tsv"
  log "fin $n exit=$rc ${d}s"
  [ "$rc" -eq 0 ] && touch "$EV/.hecho/$n"
  return $rc
}

[ -f "$EV/pasos.tsv" ] || printf 'paso\tinicio\texit\tsegundos\tcomando\n' > "$EV/pasos.tsv"
log "código $RAIZ  datos $DATOS  salidas $SALIDAS"
[ -x "$PY" ] || { log "falta .venv: corre 'make install' en $RAIZ"; exit 2; }
case "$SALIDAS/" in "$DATOS/"*) log "las salidas no pueden estar dentro de los datos"; exit 2;; esac

# 0. Entorno y árbol limpio (la etapa sellada no firma con cambios).
{
  echo "fecha: $(date '+%Y-%m-%d %H:%M:%S %Z')"; sw_vers 2>/dev/null; uname -a
  echo "cpu: $(sysctl -n machdep.cpu.brand_string 2>/dev/null) núcleos $(sysctl -n hw.ncpu 2>/dev/null)"
  echo "ram_bytes: $(sysctl -n hw.memsize 2>/dev/null)"; "$PY" --version
  echo "commit: $(git rev-parse HEAD)  rama: $(git branch --show-current)"; git log -1 --format='%H %ad %s'
  echo "disco: $(df -h "$DISCO" | tail -1)"; diskutil info "$DISCO" 2>/dev/null | grep -E "File System Personality|Volume Name"
} > "$EV/00-entorno.txt" 2>&1
"$PY" -m pip freeze > "$EV/01-pip-freeze.txt" 2>&1
git status --porcelain > "$EV/02-git-status-inicio.txt"
if [ -s "$EV/02-git-status-inicio.txt" ]; then log "árbol de git con cambios: ver 02-git-status-inicio.txt"; exit 3; fi

# 1. Espacio: lo que falta de los 60 crudos (Content-Length de PRIDE) más el margen.
if [ ! -f "$EV/.hecho/10-espacio" ]; then
  mkdir -p "$CRUDOS"
  curl -fsSL --retry 5 -o "$EV/checksum_pride.txt" "$URL/checksum.txt" || { log "no se pudo bajar checksum.txt de PRIDE"; exit 4; }
  # checksum.txt de PRIDE trae rutas de Windows (D:\...\CN_01_DIA.raw): solo el nombre.
  tr '\\' '/' < "$EV/checksum_pride.txt" | grep -oE '[^/[:space:]]+\.raw' | sort -u > "$EV/crudos_lista.txt"
  n=$(wc -l < "$EV/crudos_lista.txt" | tr -d ' ')
  [ "$n" -eq 60 ] || { log "checksum.txt de PRIDE nombra $n crudos, se esperaban 60"; exit 4; }
  cat "$EV/checksum_pride.txt" > "$CRUDOS/checksum.txt"
  falta=0; total=0
  while read -r f; do
    b=0; k=0
    while [ "$b" -eq 0 ] && [ "$k" -lt 5 ]; do  # PRIDE a veces no contesta el HEAD: reintentar
      b=$(curl -fsIL --retry 3 "$URL/$f" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v+0}')
      k=$((k + 1)); [ "$b" -eq 0 ] && sleep 5
    done
    # Sin respuesta: cota alta (el mayor crudo pesa 1,31 GB) para no quedarse corto de espacio.
    [ "$b" -eq 0 ] && { b=1400000000; echo "aviso: tamaño de $f estimado" >&2; }
    total=$((total + b)); l=0
    [ -f "$CRUDOS/$f" ] && l=$(stat -f %z "$CRUDOS/$f")
    [ -f "$CRUDOS/$f.parcial" ] && l=$(stat -f %z "$CRUDOS/$f.parcial")
    [ "$l" -lt "$b" ] && falta=$((falta + b - l))
    printf '%s\t%s\t%s\n' "$f" "$b" "$l"
  done < "$EV/crudos_lista.txt" > "$EV/10-crudos-tamanos.tsv" 2> "$EV/10-avisos.txt"
  libre=$(( $(df -k "$DISCO" | tail -1 | awk '{print $4}') * 1024 ))
  [ "${SALTAR_DESCARGA:-0}" = 1 ] && falta=0
  necesita=$(( falta + MARGEN_GB * 1073741824 ))
  echo "crudos_total_bytes=$total falta_bytes=$falta libre_bytes=$libre necesita_bytes=$necesita" | tee "$EV/10-espacio.txt" | tee -a "$EV/corrida.log"
  if [ "$libre" -lt "$necesita" ]; then log "NO HAY ESPACIO: faltan $(( (necesita - libre) / 1073741824 )) GB"; exit 5; fi
  touch "$EV/.hecho/10-espacio"
fi

# 2. Ficheros públicos (PRIDE, Zenodo, contaminantes) y huellas. No se corre `make hpa`:
#    reescribiría la tabla sellada del HPA con la versión actual.
paso 20-datos make datos WORKSPACE="$DATOS"
paso 21-verificar-datos make verificar-datos WORKSPACE="$DATOS"

# 3. Crudos que faltan, en paralelo y reanudables (curl -C - sobre <crudo>.parcial).
bajar() {  # $1 = nombre del crudo
  local f="$1" i
  [ -f "$CRUDOS/$f" ] && { echo "ya estaba $f"; return 0; }
  for i in 1 2 3 4 5; do
    if curl -fL --retry 10 --retry-delay 30 -C - -sS -o "$CRUDOS/$f.parcial" "$URL/$f"; then
      mv "$CRUDOS/$f.parcial" "$CRUDOS/$f" && { echo "bajado $f (intento $i)"; return 0; }
    fi
    sleep 60
  done
  echo "FALLA $f"; return 1
}
descargar_crudos() {
  xargs -P "$PARALELO" -n 1 bash -c 'bajar "$0"' < "$EV/crudos_lista.txt"
}
export -f bajar; export CRUDOS URL
if [ "${SALTAR_DESCARGA:-0}" != 1 ]; then
  paso 30-descarga-crudos descargar_crudos
fi
# SHA-1 de los 60 crudos contra PRIDE, en solo lectura (ignora ._*).
paso 31-crudos-sha1 "$PY" scripts/crudos_solo_lectura.py --crudos "$CRUDOS" --salida "$EV/31-crudos_sha1.tsv"

# 4. Calidad del código y regresión v1 (re-ejecuta el contraste en un temporal).
paso 40-lint make lint
paso 41-test make test
paso 42-test-e2e make test-e2e
paso 43-regresion-v1 make regresion-v1 WORKSPACE="$DATOS"

# 5. Etapa v3_7 completa: lee de DATOS, escribe en SALIDAS. Se repite desde cero si falló.
if [ ! -f "$EV/.hecho/50-v3-7" ]; then rm -rf "$SALIDAS/results/v3_7"; fi
paso 50-v3-7 make v3-7 WORKSPACE="$SALIDAS" DATA_DIR="$DATOS"
paso 51-verificar make verificar WORKSPACE="$SALIDAS"
paso 52-comparar-salidas "$PY" scripts/comparar_salidas.py --nueva "$SALIDAS/results/v3_7" --referencia "$RAIZ/results/v3_7" --salida "$EV/52-comparar_salidas.tsv"

# 6. Portabilidad: demo PXD011804 dos veces y comparación byte a byte.
for k in 1 2; do
  [ -f "$EV/.hecho/60-demo-$k" ] || rm -rf "$SALIDAS/demo-$k"
  paso 60-demo-$k make demo-pxd011804 WORKSPACE="$SALIDAS/demo-$k"
done

# 7. Checksums de todo lo producido (sin ._*) y resumen.
( cd "$SALIDAS" && find results demo-1/results demo-2/results -type f ! -name '._*' 2>/dev/null | sort | while read -r f; do shasum -a 256 "$f"; done ) > "$EV/70-sha256-salidas.txt"
git status --porcelain > "$EV/71-git-status-final.txt"
"$PY" scripts/resumen_evidencias.py --salidas "$SALIDAS" --datos "$DATOS" --referencia "$RAIZ/results/v3_7" > "$EV/72-resumen.log" 2>&1
log "RESUMEN: $EV/RESUMEN-EVIDENCIAS.md"
awk -F'\t' 'NR>1 && $3!=0 {m=1} END{exit m}' "$EV/pasos.tsv"
