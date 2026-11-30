#!/usr/bin/env python3
"""Escribe evidencias/RESUMEN-EVIDENCIAS.md a partir de lo que dejó corrida_nocturna.sh.

Solo lee logs, tablas y certificados; no recalcula nada. Lo que falta se
anota como «no disponible».
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

PAQUETES = ("numpy", "pandas", "scipy", "scikit-learn", "statsmodels", "PyYAML", "directlfq", "gseapy", "shap", "openpyxl", "pytest", "ruff")
VOLATILES = {"sello", "fecha_utc", "inicio", "fin", "pid", "run_id", "started_at", "finished_at", "sha256_fuente"}


def leer(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""


def ultima(path: Path, contiene: str = "") -> str:
    lineas = [x for x in leer(path).splitlines() if x.strip() and not x.startswith("# ") and contiene in x]
    return lineas[-1].strip() if lineas else "no disponible"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def limpiar(x):
    if isinstance(x, dict):
        return {k: limpiar(v) for k, v in x.items() if k not in VOLATILES}
    if isinstance(x, list):
        return [limpiar(v) for v in x]
    return x


def comparar_demos(salidas: Path) -> list[str]:
    a, b = salidas / "demo-1" / "results", salidas / "demo-2" / "results"
    if not a.is_dir() or not b.is_dir():
        return ["Demo: no disponible."]
    iguales = solo_sello = distintos = 0
    detalle = []
    for f in sorted(p for p in a.rglob("*") if p.is_file() and not p.name.startswith("._")):
        g = b / f.relative_to(a)
        if not g.is_file():
            distintos += 1
            detalle.append(f"falta en demo-2: {f.relative_to(a)}")
        elif sha256(f) == sha256(g):
            iguales += 1
        elif f.suffix == ".json" and limpiar(json.loads(leer(f))) == limpiar(json.loads(leer(g))):
            solo_sello += 1
        else:
            distintos += 1
            detalle.append(f"distinto: {f.relative_to(a)}")
    lineas = [f"Demo PXD011804, corrida 1 frente a 2: {iguales} ficheros idénticos en bytes, {solo_sello} JSON que solo difieren en sello/fecha/pid, {distintos} distintos."]
    lineas += [f"- {d}" for d in detalle[:20]]
    cert = salidas / "demo-1" / "results" / "casos" / "pxd011804" / "certificado.json"
    if cert.is_file():
        c = json.loads(leer(cert))
        lineas.append(f"Certificado de la demo: {c.get('estado')}, {sum(1 for x in c['casillas'] if x['estado'] == 'pasa')}/{len(c['casillas'])} casillas pasan.")
        for x in c["casillas"]:
            if x["nombre"].count("_frente_a_"):
                v = x["valor"]
                lineas.append(f"- {x['nombre']}: n={v.get('n')}, diferente={v.get('diferente')}, equivalente={v.get('equivalente')}, indeterminada={v.get('indeterminada')}")
    return lineas


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--salidas", type=Path, required=True)
    ap.add_argument("--datos", type=Path, required=True)
    ap.add_argument("--referencia", type=Path, required=True)
    args = ap.parse_args()
    ev = args.salidas / "evidencias"
    out = ["# Evidencias de reproducibilidad, corrida completa", ""]
    out += ["## Entorno", "", "```", leer(ev / "00-entorno.txt").strip() or "no disponible", "```", ""]
    freeze = [x for x in leer(ev / "01-pip-freeze.txt").splitlines() if x.split("==")[0] in PAQUETES]
    out += ["Paquetes: " + ", ".join(freeze), "", f"Datos: `{args.datos}`. Salidas: `{args.salidas}`.", ""]
    out += ["## Pasos", "", "| paso | inicio | exit | segundos |", "| --- | --- | --- | --- |"]
    with (ev / "pasos.tsv").open(encoding="utf-8") as f:
        for fila in csv.DictReader(f, delimiter="\t"):
            out.append(f"| {fila['paso']} | {fila['inicio']} | {fila['exit']} | {fila['segundos']} |")
    out += ["", "## Resultados", ""]
    out.append(f"- Espacio: {ultima(ev / '10-espacio.txt')}")
    no_ok = [x for x in leer(ev / "21-verificar-datos.log").splitlines() if x and not x.startswith(("ok ", "#", ".venv", "make"))]
    out.append("- Huellas de entrada (verificar-datos): " + ("todas ok" if not no_ok else "; ".join(no_ok)))
    out.append(f"- Crudos SHA-1: {ultima(ev / '31-crudos-sha1.log', 'crudos;')}")
    out.append(f"- ruff: {ultima(ev / '40-lint.log', 'passed')}")
    out.append(f"- pytest: {ultima(ev / '41-test.log', 'passed')}")
    out.append(f"- e2e: {ultima(ev / '42-test-e2e.log', 'passed')}")
    out.append(f"- regresión v1: {ultima(ev / '43-regresion-v1.log', 'passed')}")
    out.append(f"- verificar (35 métricas + ficheros): {ultima(ev / '51-verificar.log', 'referencia')}")
    clases: dict[str, int] = {}
    tabla = ev / "52-comparar_salidas.tsv"
    if tabla.is_file():
        with tabla.open(encoding="utf-8") as f:
            for fila in csv.DictReader(f, delimiter="\t"):
                clases[fila["clase"]] = clases.get(fila["clase"], 0) + 1
    out.append(f"- Fichero a fichero frente a `{args.referencia}`: " + (", ".join(f"{k} {v}" for k, v in sorted(clases.items())) or "no disponible"))
    cert = args.salidas / "results" / "v3_7" / "certificado.json"
    if cert.is_file():
        c = json.loads(leer(cert))
        fallan = [x["nombre"] for x in c.get("casillas", []) if x.get("estado") != "pasa"]
        out.append(f"- Certificado v3_7: {c.get('estado')}, {len(c.get('casillas', [])) - len(fallan)}/{len(c.get('casillas', []))} casillas pasan" + (f"; no pasan: {', '.join(fallan)}" if fallan else ""))
    else:
        motivo = ultima(ev / "50-v3-7.log", "FaltanInsumos") if "FaltanInsumos" in leer(ev / "50-v3-7.log") else ultima(ev / "50-v3-7.log", "Error")
        out.append(f"- Certificado v3_7: no disponible (la etapa no llegó al cierre). Motivo: {motivo}")
    out += ["", "## Portabilidad", "", *comparar_demos(args.salidas), ""]
    out += ["## Checksums", "", f"SHA-256 de todas las salidas: `evidencias/70-sha256-salidas.txt` ({len(leer(ev / '70-sha256-salidas.txt').splitlines())} ficheros).", ""]
    estado_git = leer(ev / "71-git-status-final.txt").strip()
    out.append("Árbol de git al final: " + ("limpio" if not estado_git else f"con cambios: {estado_git}"))
    (ev / "RESUMEN-EVIDENCIAS.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print(ev / "RESUMEN-EVIDENCIAS.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
