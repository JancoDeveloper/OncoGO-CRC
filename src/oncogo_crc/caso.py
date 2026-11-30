"""Configuración del caso de estudio.

El núcleo del flujo no sabe de qué enfermedad, tejido o cohorte se trata.
Lo que depende del caso (grupos, prefijos de corrida, paneles de genes,
nombres de fichero de las cohortes, informe sellado, entradas declaradas y
casillas del certificado) se lee de un YAML en ``config/casos/``.

Por defecto se carga ``config/casos/crc.yaml``, el caso de la corrida
sellada v3.7. ``ONCOGO_CASO`` (ruta o id) o ``--caso`` en la CLI eligen otro.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

CASO_POR_DEFECTO = "crc"
_SIN_VALOR = object()


class FaltaEnCaso(KeyError):
    """La clave no está en el YAML del caso."""


def _raiz() -> Path:
    return Path(__file__).resolve().parents[2]


def ruta_del_caso(root: Path | None = None, caso: str | Path | None = None) -> Path:
    """``caso`` puede ser un id (``crc``), una ruta relativa a la raíz o una absoluta."""
    base = (root or _raiz()).resolve()
    valor = caso if caso not in (None, "") else os.environ.get("ONCOGO_CASO") or CASO_POR_DEFECTO
    texto = str(valor)
    candidato = Path(texto)
    if candidato.suffix in (".yaml", ".yml"):
        return candidato if candidato.is_absolute() else (base / candidato)
    return base / "config" / "casos" / f"{texto}.yaml"


@dataclass(frozen=True)
class Caso:
    id: str
    ruta: Path
    root: Path
    datos: dict[str, Any] = field(repr=False)

    def get(self, clave: str, defecto: Any = _SIN_VALOR) -> Any:
        """Lee ``a.b.c``. Sin ``defecto``, una clave ausente es un error."""
        actual: Any = self.datos
        for parte in clave.split("."):
            if isinstance(actual, dict) and parte in actual:
                actual = actual[parte]
            else:
                if defecto is _SIN_VALOR:
                    raise FaltaEnCaso(f"{self.ruta.name}: falta {clave}")
                return defecto
        return actual

    @property
    def relativa(self) -> str:
        try:
            return self.ruta.resolve().relative_to(self.root).as_posix()
        except ValueError:
            return self.ruta.as_posix()

    # --- Accesos con nombre: los usa el código de las etapas -----------------

    def tejido_lfq_protein_groups(self) -> str:
        return str(self.get("cohortes.tejido_lfq.protein_groups"))

    def informe_suero(self) -> str:
        return str(self.get("cohortes.suero_dia.informe"))

    def informe_sellado(self) -> tuple[str | None, int | None, bool]:
        """(sha256 en mayúsculas, bytes, exigir). Sin sello declarado, (None, None, False)."""
        sha = self.get("cohortes.suero_dia.sha256", None)
        tam = self.get("cohortes.suero_dia.bytes", None)
        exigir = bool(self.get("cohortes.suero_dia.exigir_informe_sellado", False))
        return (str(sha).upper() if sha else None, int(tam) if tam is not None else None, exigir)

    def prefijos_grupo(self) -> tuple[tuple[str, str], ...]:
        filas = self.get("cohortes.suero_dia.prefijos_grupo", []) or []
        return tuple((str(f["prefijo"]), str(f["grupo"])) for f in filas)

    def contrastes_suero(self) -> dict[str, tuple[str, str]]:
        datos = self.get("cohortes.suero_dia.contrastes", {}) or {}
        return {str(k): (str(v[0]), str(v[1])) for k, v in datos.items()}

    def panel(self, nombre: str) -> tuple[str, ...]:
        return tuple(str(g) for g in self.get(f"paneles.{nombre}"))

    def entradas(self) -> tuple[str, ...]:
        return tuple(str(r) for r in self.get("entradas", []) or [])

    def entradas_heredadas(self) -> dict[str, str]:
        datos = self.get("entradas_heredadas", {}) or {}
        return {str(k): str(v).lower() for k, v in datos.items()}


def grupo_por_prefijo(nombre: str, prefijos: tuple[tuple[str, str], ...]) -> str | None:
    """Primer prefijo que coincide con el nombre de la corrida (sin ruta)."""
    base = str(nombre).replace("\\", "/").split("/")[-1]
    for prefijo, grupo in prefijos:
        if base.startswith(prefijo):
            return grupo
    return None


def cargar_caso(root: Path | None = None, caso: str | Path | None = None) -> Caso:
    base = (root or _raiz()).resolve()
    ruta = ruta_del_caso(base, caso)
    return _cargar(str(ruta.resolve()), str(base))


@lru_cache(maxsize=16)
def _cargar(ruta: str, root: str) -> Caso:
    path = Path(ruta)
    if not path.is_file():
        raise FileNotFoundError(f"no existe la configuración de caso {path}")
    datos = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    if not isinstance(datos, dict) or "id" not in datos:
        raise ValueError(f"{path}: el caso necesita al menos la clave id")
    return Caso(id=str(datos["id"]), ruta=path, root=Path(root), datos=datos)


def caso_activo(root: Path | None = None) -> Caso:
    """El caso de esta ejecución: ``ONCOGO_CASO`` o ``crc``."""
    return cargar_caso(root)


def caso_crc(root: Path | None = None) -> Caso:
    """El caso CRC, explícito. Lo usan los módulos del bloque CRC (hipótesis H1–H10)."""
    return cargar_caso(root, CASO_POR_DEFECTO)


def caso_de(settings) -> Caso:
    """El caso de unos ajustes. Si el objeto no trae ``caso`` (ajustes de prueba), CRC."""
    caso = getattr(settings, "caso", None)
    if isinstance(caso, Caso):
        return caso
    root = getattr(settings, "root", None)
    if root is not None and (Path(root) / "config" / "casos" / f"{CASO_POR_DEFECTO}.yaml").is_file():
        return caso_crc(Path(root))
    return caso_crc()
