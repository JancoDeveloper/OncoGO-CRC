"""Metadatos de muestra tipo SDRF (Sample and Data Relationship Format).

El SDRF de ProteomeXchange (Dai et al. 2021, doi:10.1038/s41467-021-26111-3)
tiene una fila por muestra × fichero, con columnas ``source name``,
``characteristics[...]``, ``assay name``, ``comment[...]`` y
``factor value[...]``. Aquí solo se usa lo que hace falta para el diseño:

- de qué grupo es cada muestra (una columna, por defecto ``factor value[disease]``);
- qué columna de la matriz cuantitativa es (por plantilla a partir de una columna
  del SDRF, por defecto ``assay name``);
- opcionalmente, el participante para un diseño pareado.

Los valores que el SDRF no trae o trae como «not available» se pueden
renombrar en el caso (``grupos.renombrar``): es un hallazgo que se documenta,
no una corrección silenciosa.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

NO_DISPONIBLE = {"not available", "not applicable", "na", "n/a", ""}


def leer_sdrf(path: Path) -> pd.DataFrame:
    tabla = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    tabla.columns = [str(c).strip() for c in tabla.columns]
    if "source name" not in [c.lower() for c in tabla.columns]:
        raise ValueError(f"{path}: un SDRF necesita la columna «source name»")
    return tabla


def _columna(tabla: pd.DataFrame, nombre: str) -> str:
    """Busca la columna sin distinguir mayúsculas. Error si no está."""
    for col in tabla.columns:
        if col.lower() == nombre.lower():
            return col
    raise KeyError(f"el SDRF no trae la columna «{nombre}»; columnas: {list(tabla.columns)}")


def diseno_desde_sdrf(
    tabla: pd.DataFrame,
    *,
    columna_grupo: str = "factor value[disease]",
    columna_muestra: str = "assay name",
    plantilla_columna: str = "{muestra}",
    quitar: str = "",
    renombrar: dict[str, str] | None = None,
    asignar: list[dict] | None = None,
    columna_participante: str | None = None,
) -> pd.DataFrame:
    """Una fila por muestra: muestra, columna (en la matriz), grupo y participante.

    ``quitar`` es una expresión regular que se borra del valor de
    ``columna_muestra`` antes de aplicar ``plantilla_columna``. Ejemplo
    (PXD011804): assay name «Serum_CCA1», quitar «^Serum_», plantilla
    «LFQ intensity {muestra}» → «LFQ intensity CCA1».
    """
    renombrar = {str(k): str(v) for k, v in (renombrar or {}).items()}
    # ``asignar``: [{patron, grupo}] sobre ``columna_muestra``. Tiene prioridad
    # sobre la columna de grupo y queda anotado en origen_grupo.
    c_grupo = _columna(tabla, columna_grupo)
    c_muestra = _columna(tabla, columna_muestra)
    c_part = _columna(tabla, columna_participante) if columna_participante else None
    patron = re.compile(quitar) if quitar else None
    reglas = [(re.compile(str(r["patron"])), str(r["grupo"])) for r in (asignar or [])]
    filas = []
    for fila in tabla.to_dict("records"):
        muestra = str(fila[c_muestra]).strip()
        corta = patron.sub("", muestra) if patron else muestra
        grupo_crudo = str(fila[c_grupo]).strip()
        grupo = renombrar.get(grupo_crudo, grupo_crudo)
        origen = "sdrf"
        for regla, destino in reglas:
            if regla.search(muestra):
                grupo, origen = destino, "regla_del_caso"
                break
        filas.append({
            "muestra": muestra,
            "columna": plantilla_columna.format(muestra=corta),
            "grupo_sdrf": grupo_crudo,
            "grupo": grupo,
            "origen_grupo": origen,
            "participante": str(fila[c_part]).strip() if c_part else "",
        })
    diseno = pd.DataFrame(filas).drop_duplicates("columna", keep="first")
    sin_grupo = diseno.loc[diseno["grupo"].str.lower().isin(NO_DISPONIBLE), "muestra"].tolist()
    if sin_grupo:
        raise ValueError(
            f"{len(sin_grupo)} muestras del SDRF sin grupo ({sin_grupo[:3]}…). "
            "Decláralo en el caso con grupos.renombrar o corrige el SDRF."
        )
    return diseno.reset_index(drop=True)


def columnas_por_grupo(diseno: pd.DataFrame, columnas_matriz: list[str]) -> dict[str, list[str]]:
    """Grupo → columnas presentes en la matriz. Falla si una columna del SDRF no está."""
    presentes = set(map(str, columnas_matriz))
    faltan = [c for c in diseno["columna"] if c not in presentes]
    if faltan:
        raise ValueError(f"columnas del SDRF que no están en la matriz: {faltan[:5]}")
    grupos: dict[str, list[str]] = {}
    for fila in diseno.itertuples(index=False):
        grupos.setdefault(str(fila.grupo), []).append(str(fila.columna))
    return grupos


def pares_por_participante(diseno: pd.DataFrame, grupo_a: str, grupo_b: str) -> list[tuple[str, str]]:
    """Pares (columna A, columna B) del mismo participante, para diseños pareados (p. ej. TMT tumor/normal).

    Un participante con más de una columna en un grupo es un error: el caso debe decidir cuál entra.
    """
    if not diseno["participante"].astype(str).str.len().gt(0).all():
        raise ValueError("diseño pareado sin participante: declara diseno.columna_participante en el caso")
    pares = []
    for participante, filas in diseno.groupby("participante", sort=True):
        col_a = filas.loc[filas["grupo"].eq(grupo_a), "columna"].tolist()
        col_b = filas.loc[filas["grupo"].eq(grupo_b), "columna"].tolist()
        if len(col_a) > 1 or len(col_b) > 1:
            raise ValueError(f"participante {participante} con más de una muestra en {grupo_a} o {grupo_b}")
        if col_a and col_b:
            pares.append((str(col_a[0]), str(col_b[0])))
    return pares
