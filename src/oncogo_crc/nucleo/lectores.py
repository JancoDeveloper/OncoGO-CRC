"""Lectores de matrices cuantitativas: MaxQuant y DIA-NN.

Devuelven proteínas en filas (índice = identificador del grupo de proteínas)
y una columna por muestra, en log2. El 0 de MaxQuant y los vacíos son
ausencia: no se imputa ni se suma un desplazamiento.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

MARCAS_MAXQUANT = ("Reverse", "Potential contaminant", "Contaminant", "Only identified by site")


def leer_protein_groups(
    path: Path,
    columnas: list[str],
    *,
    id_columna: str = "Protein IDs",
    quitar_marcas: bool = True,
    min_peptidos_unicos: int = 0,
) -> tuple[pd.DataFrame, dict]:
    """proteinGroups.txt de MaxQuant → (matriz log2, resumen del filtrado).

    ``columnas`` son las columnas de intensidad (p. ej. «LFQ intensity X»),
    que vienen del SDRF a través del caso. Se quitan las filas marcadas como
    Reverse, contaminante u «Only identified by site» y, si se pide, las que
    tienen menos péptidos únicos que ``min_peptidos_unicos``.
    """
    cabecera = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    faltan = [c for c in [id_columna, *columnas] if c not in cabecera]
    if faltan:
        raise ValueError(f"{Path(path).name}: faltan columnas {faltan[:5]}")
    marcas = [c for c in MARCAS_MAXQUANT if c in cabecera]
    extra = ["Unique peptides"] if min_peptidos_unicos and "Unique peptides" in cabecera else []
    usar = [id_columna, *marcas, *extra, *columnas]
    tabla = pd.read_csv(path, sep="\t", usecols=usar, low_memory=False)
    resumen = {"filas_leidas": int(len(tabla))}
    if quitar_marcas:
        for marca in marcas:
            fuera = tabla[marca].astype(str).str.strip().eq("+")
            resumen[f"fuera_{marca.lower().replace(' ', '_')}"] = int(fuera.sum())
            tabla = tabla.loc[~fuera]
    if extra:
        pocos = pd.to_numeric(tabla["Unique peptides"], errors="coerce").fillna(0) < min_peptidos_unicos
        resumen["fuera_pocos_peptidos_unicos"] = int(pocos.sum())
        tabla = tabla.loc[~pocos]
    tabla = tabla.drop_duplicates(id_columna, keep="first").set_index(id_columna)
    tabla.index = tabla.index.astype(str)
    valores = tabla[columnas].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        log2 = np.where(valores > 0, np.log2(valores), np.nan)
    mat = pd.DataFrame(log2, index=tabla.index, columns=columnas)
    resumen["filas_finales"] = int(len(mat))
    resumen["celdas_observadas"] = int(np.isfinite(log2).sum())
    resumen["celdas_totales"] = int(log2.size)
    return mat, resumen


def leer_pg_matrix_diann(path: Path, columnas: list[str] | None = None, *, id_columna: str = "Protein.Group") -> tuple[pd.DataFrame, dict]:
    """report.pg_matrix.tsv de DIA-NN (una columna por corrida) → matriz log2.

    Las columnas de corrida pueden traer la ruta del fichero; se compara por
    el nombre sin ruta ni extensión.
    """
    tabla = pd.read_csv(path, sep="\t", low_memory=False)
    no_muestra = {"Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description"}
    corridas = [c for c in tabla.columns if c not in no_muestra]
    corto = {c: Path(str(c).replace("\\", "/")).stem for c in corridas}
    if columnas is not None:
        inverso = {v: k for k, v in corto.items()}
        faltan = [c for c in columnas if c not in inverso and c not in corridas]
        if faltan:
            raise ValueError(f"{Path(path).name}: faltan corridas {faltan[:5]}")
        elegidas = [c if c in corridas else inverso[c] for c in columnas]
    else:
        elegidas = corridas
    tabla = tabla.drop_duplicates(id_columna, keep="first").set_index(id_columna)
    valores = tabla[elegidas].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        log2 = np.where(valores > 0, np.log2(valores), np.nan)
    nombres = list(columnas) if columnas is not None else [corto[c] for c in elegidas]
    mat = pd.DataFrame(log2, index=tabla.index.astype(str), columns=nombres)
    return mat, {"filas_leidas": int(len(tabla)), "filas_finales": int(len(mat)), "celdas_observadas": int(np.isfinite(log2).sum()), "celdas_totales": int(log2.size)}


def centrar_por_mediana(mat: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, float]]:
    """Resta a cada muestra su mediana log2 y suma la mediana global (escala conservada)."""
    medianas = mat.median(axis=0, skipna=True)
    global_ = float(np.nanmedian(medianas.to_numpy(dtype=float)))
    centrada = mat.sub(medianas, axis=1) + global_
    return centrada, {str(k): float(v) for k, v in medianas.items()}


def leer_matriz_log2(path: Path, columnas: list[str] | None = None, *, id_columna: str) -> tuple[pd.DataFrame, dict]:
    """Matriz ya en log2 (filas = proteínas, columnas = muestras), p. ej. log ratio TMT de CPTAC/PDC."""
    tabla = pd.read_csv(path, sep="\t", low_memory=False)
    mat = tabla.set_index(id_columna)
    if columnas is not None:
        mat = mat[[c for c in columnas if c in mat.columns]]
    mat = mat.apply(pd.to_numeric, errors="coerce")
    mat = mat.loc[mat.notna().any(axis=1)]
    return mat, {"filas_leidas": int(len(tabla)), "filas_finales": int(len(mat)),
                 "celdas_observadas": int(mat.notna().to_numpy().sum()), "celdas_totales": int(mat.size)}
