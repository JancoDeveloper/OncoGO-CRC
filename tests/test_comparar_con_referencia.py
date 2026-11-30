"""scripts/comparar_con_referencia.py ignora los ficheros AppleDouble de macOS."""

from __future__ import annotations

import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "comparar_con_referencia.py"


def _modulo():
    spec = importlib.util.spec_from_file_location("comparar_con_referencia", SCRIPT)
    modulo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(modulo)
    return modulo


def _escribir(carpeta: Path, nombre: str, contenido: bytes) -> None:
    carpeta.mkdir(parents=True, exist_ok=True)
    (carpeta / nombre).write_bytes(contenido)


def test_ignora_appledouble_en_la_corrida_nueva(tmp_path):
    comparar = _modulo()
    nueva, referencia = tmp_path / "nueva", tmp_path / "referencia"
    _escribir(nueva, "tabla.tsv", b"a\tb\n1\t2\n")
    _escribir(referencia, "tabla.tsv", b"a\tb\n1\t2\n")
    _escribir(nueva, "._tabla.tsv", b"\x00\x05\x16\x07metadatos de macOS")
    _escribir(nueva, "._resumen.json", b"\x00\x05\x16\x07")
    assert comparar.ficheros(nueva, referencia) == []


def test_ignora_appledouble_en_la_referencia(tmp_path):
    comparar = _modulo()
    nueva, referencia = tmp_path / "nueva", tmp_path / "referencia"
    _escribir(nueva, "tabla.tsv", b"x\n")
    _escribir(referencia, "tabla.tsv", b"x\n")
    _escribir(referencia, "._tabla.tsv", b"\x00\x05\x16\x07")
    assert comparar.ficheros(nueva, referencia) == []


def test_sigue_detectando_diferencias_reales(tmp_path):
    comparar = _modulo()
    nueva, referencia = tmp_path / "nueva", tmp_path / "referencia"
    _escribir(nueva, "tabla.tsv", b"x\n")
    _escribir(referencia, "tabla.tsv", b"y\n")
    _escribir(nueva, "solo_nueva.tsv", b"z\n")
    _escribir(nueva, "._tabla.tsv", b"\x00")
    assert comparar.ficheros(nueva, referencia) == ["solo_nueva.tsv", "tabla.tsv"]
