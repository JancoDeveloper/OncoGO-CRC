"""Huellas SHA-256 de las entradas declaradas por el caso.

En v4.0.0 la corrida v3.7 registraba el SHA-256 de las entradas heredadas de
la etapa v1 (results/certified/…) pero no lo comparaba. Aquí se compara.
"""

from __future__ import annotations

import hashlib
from pathlib import Path


class HuellaDistinta(RuntimeError):
    """Una entrada heredada no es la sellada."""


def sha256(path: Path) -> str:
    resumen = hashlib.sha256()
    with Path(path).open("rb") as fichero:
        for bloque in iter(lambda: fichero.read(1 << 20), b""):
            resumen.update(bloque)
    return resumen.hexdigest()


def resolver(settings, relativa: str) -> Path:
    """config/ se lee del repositorio; lo demás, del espacio de datos."""
    return settings.root / relativa if relativa.startswith("config/") else settings.resolve(relativa)


def comparar_huellas(settings, esperadas: dict[str, str]) -> list[dict]:
    """Una fila por entrada: ruta, esperado, observado y estado (coincide / distinta / ausente)."""
    filas = []
    for relativa, esperado in esperadas.items():
        ruta = resolver(settings, relativa)
        if not ruta.is_file():
            filas.append({"ruta": relativa, "esperado": esperado, "observado": None, "estado": "ausente"})
            continue
        observado = sha256(ruta)
        estado = "coincide" if observado.lower() == str(esperado).lower() else "distinta"
        filas.append({"ruta": relativa, "esperado": esperado, "observado": observado, "estado": estado})
    return filas


def exigir_huellas(filas: list[dict], *, permitir_distintas: bool = False) -> None:
    """Detiene la corrida si una entrada heredada falta o no es la sellada.

    ``permitir_distintas`` (ONCOGO_PERMITIR_CONTRASTE_RECALCULADO=1) deja seguir
    con un contraste recalculado; la casilla «entradas» lo marca como falla y el
    certificado sale no_publicable.
    """
    ausentes = [f["ruta"] for f in filas if f["estado"] == "ausente"]
    distintas = [f for f in filas if f["estado"] == "distinta"]
    if ausentes:
        raise HuellaDistinta(f"faltan entradas heredadas: {ausentes}")
    if distintas and not permitir_distintas:
        detalle = "; ".join(f"{f['ruta']}: {f['observado']} != {f['esperado']}" for f in distintas)
        raise HuellaDistinta(
            "una entrada heredada no es la sellada (" + detalle + "). "
            "Bájala con `make descargar` o, para seguir con un contraste recalculado "
            "y un certificado no_publicable, exporta ONCOGO_PERMITIR_CONTRASTE_RECALCULADO=1."
        )


def escribir_manifiesto(settings, entradas: tuple[str, ...], destino: Path, extra: list[str] | None = None) -> Path:
    """Una línea «sha256  ruta» por entrada; «AUSENTE  ruta» si falta o está vacía."""
    lineas = []
    for relativa in entradas:
        ruta = resolver(settings, relativa)
        if ruta.is_file() and ruta.stat().st_size > 0:
            lineas.append(f"{sha256(ruta)}  {relativa}")
        else:
            lineas.append(f"AUSENTE  {relativa}")
    lineas.extend(extra or [])
    destino.parent.mkdir(parents=True, exist_ok=True)
    destino.write_text("\n".join(lineas) + "\n", encoding="utf-8")
    return destino
