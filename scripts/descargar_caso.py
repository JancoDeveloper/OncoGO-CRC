#!/usr/bin/env python3
"""Descarga las fuentes que declara un caso (config/casos/<id>.yaml, clave fuentes) y comprueba su SHA-256.

Uso: python scripts/descargar_caso.py --caso pxd011804 --workspace workspace
No vuelve a bajar un fichero cuya huella ya coincide. Si la huella no
coincide, sale con código 1 y deja el fichero para inspección.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "src"))

from oncogo_crc.caso import cargar_caso  # noqa: E402
from oncogo_crc.nucleo.integridad import sha256  # noqa: E402


def descargar(url: str, destino: Path) -> None:
    destino.parent.mkdir(parents=True, exist_ok=True)
    temporal = destino.with_suffix(destino.suffix + ".parcial")
    subprocess.run(["curl", "-fsSL", "--retry", "5", "-o", str(temporal), url], check=True)
    temporal.replace(destino)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--caso", required=True)
    parser.add_argument("--workspace", type=Path, required=True)
    args = parser.parse_args()
    caso = cargar_caso(RAIZ, args.caso)
    fallos = 0
    for fuente in caso.get("fuentes", []) or []:
        destino = args.workspace.resolve() / str(fuente["rel"])
        esperado = str(fuente["sha256"]).lower()
        if destino.is_file() and sha256(destino) == esperado:
            print(f"[ok] {fuente['rel']}")
            continue
        print(f"[descarga] {fuente['url']}")
        try:
            descargar(str(fuente["url"]), destino)
        except subprocess.CalledProcessError as exc:
            print(f"[falla] {fuente['rel']}: {exc}", file=sys.stderr)
            fallos += 1
            continue
        obtenido = sha256(destino)
        if obtenido != esperado:
            print(f"[falla] {fuente['rel']} sha256 {obtenido} != {esperado}", file=sys.stderr)
            fallos += 1
            continue
        print(f"[ok] {fuente['rel']} sha256 {obtenido} ({destino.stat().st_size} bytes, licencia {fuente.get('licencia', '?')})")
    return 1 if fallos else 0


if __name__ == "__main__":
    raise SystemExit(main())
