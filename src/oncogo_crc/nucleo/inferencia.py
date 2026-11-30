"""Diferencia y equivalencia por proteína, con el modelo de limma.

Para cada proteína: t moderada (prior empírico de Smyth), TREAT contra un
umbral de log2FC (McCarthy y Smyth 2009) y TOST con el mismo margen
(Schuirmann 1987); BH sobre cada familia. La clase sale de las dos pruebas:

- diferente: TREAT significativo y TOST no;
- equivalente: TOST significativo y TREAT no;
- conflicto: los dos (no debería pasar con márgenes iguales);
- indeterminada: ninguno. «No significativo» no es «sin efecto».

No imputa: cada proteína usa las celdas observadas y necesita al menos
``min_n`` por grupo. Es el mismo código que usa el suero de la corrida v3.7
(oncogo_crc.v3.suero_v32 lo importa de aquí).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from oncogo_crc.utils.moderated import moderate_table, paired_observed_stats, unpaired_observed_stats
from oncogo_crc.v3.potencia import clasificar, p_tost


def clases_diferencia_equivalencia(tabla: pd.DataFrame, p_tost_vals: np.ndarray, alpha: float) -> pd.DataFrame:
    tabla = tabla.copy()
    tabla["p_tost"] = p_tost_vals
    padj = np.full(len(tabla), np.nan)
    ok = np.isfinite(p_tost_vals)
    if ok.any():
        _, q, _, _ = multipletests(p_tost_vals[ok], alpha=alpha, method="fdr_bh")
        padj[ok] = q
    tabla["padj_tost"] = padj
    tabla["clase"] = clasificar(
        tabla["significant"].fillna(False).to_numpy(dtype=bool),
        (tabla["padj_tost"] < alpha).fillna(False).to_numpy(dtype=bool),
    )
    return tabla


def contraste_no_pareado(
    mat: pd.DataFrame,
    cols_a: list[str],
    cols_b: list[str],
    *,
    lfc: float,
    alpha: float,
    nombre: str,
    min_n: int = 3,
) -> pd.DataFrame:
    """Grupo A frente a B, muestras independientes. ``mat`` en log2, proteínas en filas."""
    coef, s2, df, stdev, n_obs = unpaired_observed_stats(
        mat[cols_a].to_numpy(dtype=float),
        mat[cols_b].to_numpy(dtype=float),
        min_n=min_n,
    )
    tabla, _, _ = moderate_table(
        protein_ids=mat.index.to_numpy(),
        coef=coef,
        s2=s2,
        df=df,
        stdev_unscaled=stdev,
        n_obs=n_obs,
        lfc=lfc,
        alpha=alpha,
        stat_method=f"moderated_t_treat_unpaired_{nombre}",
    )
    return clases_diferencia_equivalencia(
        tabla, p_tost(tabla["log2fc"].to_numpy(), tabla["se"].to_numpy(), tabla["df_total"].to_numpy(), lfc), alpha
    )


def contraste_pareado(
    mat: pd.DataFrame,
    pares: list[tuple[str, str]],
    *,
    lfc: float,
    alpha: float,
    nombre: str,
    min_n: int = 3,
) -> pd.DataFrame:
    """A frente a B dentro de cada participante (pares de columnas)."""
    a = mat[[p[0] for p in pares]].to_numpy(dtype=float)
    b = mat[[p[1] for p in pares]].to_numpy(dtype=float)
    coef, s2, df, stdev, n_obs = paired_observed_stats(a - b, min_pairs=min_n)
    tabla, _, _ = moderate_table(
        protein_ids=mat.index.to_numpy(),
        coef=coef,
        s2=s2,
        df=df,
        stdev_unscaled=stdev,
        n_obs=n_obs,
        lfc=lfc,
        alpha=alpha,
        stat_method=f"moderated_t_treat_paired_{nombre}",
    )
    return clases_diferencia_equivalencia(
        tabla, p_tost(tabla["log2fc"].to_numpy(), tabla["se"].to_numpy(), tabla["df_total"].to_numpy(), lfc), alpha
    )


def conteo_clases(tabla: pd.DataFrame) -> dict:
    clases = tabla["clase"].value_counts()
    return {
        "n": int(len(tabla)),
        "n_evaluables": int(np.isfinite(pd.to_numeric(tabla["p_value"], errors="coerce")).sum()),
        **{k: int(clases.get(k, 0)) for k in ("diferente", "equivalente", "indeterminada", "conflicto")},
    }
