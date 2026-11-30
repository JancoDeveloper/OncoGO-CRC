#!/usr/bin/env python3
"""Compara el workspace con data/checksums.sha256.

Una línea cuya ruta no existe se informa y cuenta como fallo. No descarga.
"""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]

# Diferencias ya documentadas: no se resella la huella de la corrida (falsearía
# la procedencia), pero la huella actual tiene que ser exactamente esta.
DOCUMENTADAS = {
    "config/config.yaml": (
        "1c4b4c882f64770db75f2d46b7b9b97de94a33a47639167d9eb7f63ff3b9820f",
        "4c9b873 solo cambió paths (data_workspace vacío y data_dir); ver CHANGELOG 4.1.0",
    ),
}


def sha256(path: Path) -> str:
    resumen = hashlib.sha256()
    with path.open("rb") as fichero:
        for bloque in iter(lambda: fichero.read(1 << 20), b""):
            resumen.update(bloque)
    return resumen.hexdigest()


def lineas(path: Path) -> list[tuple[str, str]]:
    salida = []
    for linea in path.read_text(encoding="utf-8").splitlines():
        texto = linea.strip()
        if not texto or texto.startswith("#"):
            continue
        digest, rel = texto.split(maxsplit=1)
        salida.append((digest, rel))
    return salida


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--manifiesto", type=Path, default=RAIZ / "data" / "checksums.sha256")
    args = parser.parse_args()
    fallos = 0
    for digest, rel in lineas(args.manifiesto):
        candidatos = [args.workspace / rel, RAIZ / rel]
        path = next((candidato for candidato in candidatos if candidato.is_file()), None)
        if path is None:
            print(f"AUSENTE  {rel}")
            fallos += 1
            continue
        hallado = sha256(path)
        if hallado != digest and DOCUMENTADAS.get(rel, ("", ""))[0] == hallado:
            print(f"documentado  {rel}: {DOCUMENTADAS[rel][1]}")
        elif hallado != digest:
            print(f"DISTINTO  {rel}")
            fallos += 1
        else:
            print(f"ok  {rel}")
    return 1 if fallos else 0


if __name__ == "__main__":
    raise SystemExit(main())
