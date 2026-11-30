"""Etapa genérica: corre un caso descrito solo por su YAML (config/casos/<id>.yaml).

Usa el núcleo sin código propio de la enfermedad:

1. compara el SHA-256 de las entradas declaradas (entradas_heredadas) y escribe el manifiesto;
2. sella la corrida (commit, árbol limpio, plan = el YAML del caso, manifiesto);
3. activa el vigilante de lecturas (solo puede leer su propia carpeta de results/);
4. lee el diseño desde el SDRF y la matriz (MaxQuant o DIA-NN);
5. para cada contraste: t moderada + TREAT + TOST + BH → diferente / equivalente / indeterminada;
6. control de cordura con una prueba estándar (t de Welch + BH) sobre los mismos datos;
7. pytest del núcleo, casillas genéricas + casillas del caso, certificado.

Escribe en ``results/casos/<id>/`` del espacio de trabajo. La carpeta tiene que
estar vacía al empezar.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from oncogo_crc.caso import Caso
from oncogo_crc.nucleo import certificado as cert
from oncogo_crc.nucleo.inferencia import contraste_no_pareado, contraste_pareado, conteo_clases
from oncogo_crc.nucleo.integridad import comparar_huellas, escribir_manifiesto, exigir_huellas, resolver
from oncogo_crc.nucleo.lectores import centrar_por_mediana, leer_matriz_log2, leer_pg_matrix_diann, leer_protein_groups
from oncogo_crc.nucleo.mapeo_gen_unico import base, gen_unico, mapa_genes
from oncogo_crc.nucleo.sdrf import columnas_por_grupo, diseno_desde_sdrf, leer_sdrf, pares_por_participante
from oncogo_crc.settings import Settings
from oncogo_crc.utils.io import write_tsv
from oncogo_crc.utils.sello import escribir_sello, exigir_arbol_limpio, hacer_sello
from oncogo_crc.v3 import vigilante


def carpeta_caso(settings: Settings, caso: Caso) -> Path:
    return settings.resolve("results") / "casos" / caso.id


class _Escritor:
    """Escribe TSV y JSON con su sello al lado, solo dentro de la carpeta del caso."""

    def __init__(self, salida: Path, sello: dict):
        self.salida = salida.resolve()
        self.sello = sello

    def _dentro(self, path: Path) -> Path:
        path = Path(path).resolve()
        if self.salida not in path.parents:
            raise RuntimeError(f"la etapa caso solo escribe en {self.salida}: {path}")
        return path

    def tsv(self, tabla: pd.DataFrame, path: Path, sello: dict | None = None) -> None:
        path = self._dentro(path)
        write_tsv(tabla, path)
        escribir_sello(path.with_name(path.name + ".sello.json"), sello or self.sello)

    def json(self, payload: dict, path: Path, sello: dict | None = None) -> None:
        path = self._dentro(path)
        cuerpo = dict(payload)
        cuerpo["sello"] = sello or self.sello
        path.write_text(json.dumps(cuerpo, indent=2, ensure_ascii=False, default=_a_json) + "\n", encoding="utf-8")
        escribir_sello(path.with_name(path.name + ".sello.json"), sello or self.sello)


def _a_json(valor):
    if isinstance(valor, (np.integer,)):
        return int(valor)
    if isinstance(valor, (np.floating,)):
        return float(valor)
    if isinstance(valor, (np.bool_,)):
        return bool(valor)
    return str(valor)


def _matriz(settings: Settings, caso: Caso, columnas: list[str]) -> tuple[pd.DataFrame, dict]:
    formato = str(caso.get("matriz.formato"))
    ruta = settings.resolve(str(caso.get("matriz.ruta")))
    if formato == "maxquant_protein_groups":
        return leer_protein_groups(
            ruta,
            columnas,
            id_columna=str(caso.get("matriz.id_columna", "Protein IDs")),
            quitar_marcas=bool(caso.get("matriz.quitar_marcas", True)),
            min_peptidos_unicos=int(caso.get("matriz.min_peptidos_unicos", 0)),
        )
    if formato == "diann_pg_matrix":
        return leer_pg_matrix_diann(ruta, columnas, id_columna=str(caso.get("matriz.id_columna", "Protein.Group")))
    if formato == "matriz_log2_tsv":
        return leer_matriz_log2(ruta, columnas, id_columna=str(caso.get("matriz.id_columna")))
    raise ValueError(
        f"formato de matriz no soportado: {formato} (maxquant_protein_groups, diann_pg_matrix o matriz_log2_tsv)"
    )


def _welch_bh(mat: pd.DataFrame, cols_a: list[str], cols_b: list[str], alpha: float, min_n: int) -> pd.DataFrame:
    """Prueba estándar: t de Welch sobre celdas observadas, BH. Sin moderar ni TREAT."""
    a = mat[cols_a].to_numpy(dtype=float)
    b = mat[cols_b].to_numpy(dtype=float)
    na = np.isfinite(a).sum(axis=1)
    nb = np.isfinite(b).sum(axis=1)
    with np.errstate(all="ignore"):
        t, p = stats.ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit")
    t = np.asarray(t, dtype=float)
    p = np.asarray(p, dtype=float)
    pocos = (na < min_n) | (nb < min_n)
    p = np.where(pocos, np.nan, p)
    padj = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        _, q, _, _ = multipletests(p[ok], alpha=alpha, method="fdr_bh")
        padj[ok] = q
    return pd.DataFrame({
        "protein_id": mat.index,
        "log2fc_welch": np.nanmean(a, axis=1) - np.nanmean(b, axis=1),
        "t_welch": t,
        "p_welch": p,
        "padj_welch": padj,
    })


def _cordura(tabla: pd.DataFrame, welch: pd.DataFrame, alpha: float, lfc: float) -> dict:
    unida = tabla.merge(welch, on="protein_id", how="inner")
    ok = np.isfinite(unida["log2fc"]) & np.isfinite(unida["log2fc_welch"])
    dif_fc = float(np.nanmax(np.abs(unida.loc[ok, "log2fc"] - unida.loc[ok, "log2fc_welch"]))) if ok.any() else float("nan")
    rho = float(stats.spearmanr(unida.loc[ok, "t_stat"], unida.loc[ok, "t_welch"]).statistic) if ok.sum() > 2 else float("nan")
    estandar = (unida["padj_welch"] < alpha) & (unida["log2fc_welch"].abs() >= lfc)
    diferente = unida["clase"].eq("diferente")
    return {
        "n_comunes": int(ok.sum()),
        "max_dif_log2fc": dif_fc,
        "spearman_t_moderada_vs_welch": rho,
        "n_diferente_treat_tost": int(diferente.sum()),
        "n_welch_bh_y_umbral": int(estandar.sum()),
        "n_en_ambos": int((diferente & estandar).sum()),
        "diferente_que_welch_no_ve": int((diferente & ~estandar).sum()),
        "welch_que_treat_no_ve": int((~diferente & estandar).sum()),
        "lectura": (
            "El log2FC es el mismo cálculo (media de observados); la t moderada ordena casi igual que la de Welch. "
            "TREAT exige |log2FC| > umbral en la prueba, no como filtro posterior, por eso es más conservadora."
        ),
    }


def run(settings: Settings) -> None:
    caso = settings.caso
    if str(caso.get("tipo", "")) != "generico":
        raise RuntimeError(
            f"el caso {caso.id} no es genérico (tipo: generico). El caso CRC se corre con --stage v3_7."
        )
    salida = carpeta_caso(settings, caso)
    salida.mkdir(parents=True, exist_ok=True)
    restos = [p.name for p in salida.iterdir() if not p.name.startswith(".")]
    if restos:
        raise RuntimeError(f"{salida} tiene restos y la etapa no empieza: {restos[:8]}")

    heredadas = comparar_huellas(settings, caso.entradas_heredadas())
    exigir_huellas(heredadas)
    manifiesto = escribir_manifiesto(settings, caso.entradas(), salida / "manifest_entradas.sha256")
    plan = settings.root / str(caso.get("preregistro"))
    etapa = f"caso_{caso.id}"
    sello = hacer_sello(settings.root, etapa=etapa, manifest=manifiesto, preregistro=plan, enmiendas=plan)
    arbol_sucio_permitido = os.environ.get("ONCOGO_PERMITIR_ARBOL_SUCIO") == "1"
    if not arbol_sucio_permitido:
        exigir_arbol_limpio(sello)
    esc = _Escritor(salida, sello)
    escribir_sello(manifiesto.with_name(manifiesto.name + ".sello.json"), sello)
    cert.escribir_corrida(salida, sello, time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), None, volcar=esc.json)
    vigilante.activar((), version=f"casos/{caso.id}")
    try:
        # --- diseño desde el SDRF
        d = caso.get("diseno")
        diseno = diseno_desde_sdrf(
            leer_sdrf(settings.root / str(d["sdrf"])),
            columna_grupo=str(d.get("columna_grupo", "factor value[disease]")),
            columna_muestra=str(d.get("columna_muestra", "assay name")),
            plantilla_columna=str(d.get("plantilla_columna", "{muestra}")),
            quitar=str(d.get("quitar", "")),
            renombrar=d.get("renombrar") or {},
            asignar=d.get("asignar") or [],
            columna_participante=d.get("columna_participante"),
        )
        esc.tsv(diseno, salida / "diseno.tsv")

        # --- matriz
        mat, resumen_matriz = _matriz(settings, caso, diseno["columna"].tolist())
        grupos = columnas_por_grupo(diseno, list(mat.columns))
        normalizacion = str(caso.get("analisis.normalizacion", "ninguna"))
        if normalizacion == "mediana":
            mat, _medianas = centrar_por_mediana(mat)
        elif normalizacion != "ninguna":
            raise ValueError(f"normalización no soportada: {normalizacion}")
        # Anotación: el mapa UniProt → gen lo elige el caso (anotacion.mapa_uniprot).
        mapa_uni = caso.get("anotacion.mapa_uniprot", None)
        mapa_uni_path = settings.resolve(str(mapa_uni)) if mapa_uni else None
        if str(caso.get("matriz.formato")) == "maxquant_protein_groups":
            mapa = mapa_genes(settings.resolve(str(caso.get("matriz.ruta"))), mapa_uni_path)
            genes = pd.Series({pid: gen_unico(pid, mapa) for pid in mat.index}, name="gen_unico")
        else:
            genes = pd.Series(dtype=object, name="gen_unico")
        uniprot = pd.Series({pid: base(str(pid).split(";")[0]) for pid in mat.index}, name="uniprot")
        resumen_matriz.update({
            "normalizacion": normalizacion,
            "muestras_por_grupo": {g: len(c) for g, c in grupos.items()},
            "proteinas_con_gen_unico": int(genes.notna().sum()) if len(genes) else 0,
        })
        esc.json(resumen_matriz, salida / "matriz.json")

        # --- contrastes
        alpha = float(caso.get("analisis.alpha"))
        lfc = float(caso.get("analisis.treat_lfc"))
        min_n = int(caso.get("analisis.min_n", 3))
        conteos: dict[str, dict] = {}
        cordura: dict[str, dict] = {}
        for nombre, (a, b) in (caso.get("analisis.contrastes") or {}).items():
            if a not in grupos or b not in grupos:
                conteos[nombre] = {"estado": "no_disponible", "motivo": f"falta el grupo {a} o {b}"}
                continue
            if bool(caso.get("analisis.pareado", False)):
                pares = pares_por_participante(diseno, a, b)
                tabla = contraste_pareado(mat, pares, lfc=lfc, alpha=alpha, nombre=nombre, min_n=min_n)
            else:
                tabla = contraste_no_pareado(mat, grupos[a], grupos[b], lfc=lfc, alpha=alpha, nombre=nombre, min_n=min_n)
            tabla.insert(1, "uniprot", tabla["protein_id"].map(uniprot))
            if len(genes):
                tabla.insert(2, "gen_unico", tabla["protein_id"].map(genes))
            tabla["grupo_a"] = a
            tabla["grupo_b"] = b
            tabla = tabla.sort_values(["clase", "padj"], kind="stable")
            esc.tsv(tabla, salida / f"contraste_{nombre}.tsv")
            conteos[nombre] = {"estado": "calculado", "grupo_a": a, "grupo_b": b,
                               "n_a": len(grupos[a]), "n_b": len(grupos[b]), **conteo_clases(tabla)}
            if str(caso.get("analisis.cordura", "")) == "welch_bh":
                welch = _welch_bh(mat, grupos[a], grupos[b], alpha, min_n)
                esc.tsv(welch, salida / f"cordura_{nombre}.tsv")
                cordura[nombre] = _cordura(tabla, welch, alpha, lfc)
        esc.json({"alpha": alpha, "treat_lfc": lfc, "min_n": min_n, "contrastes": conteos}, salida / "contrastes.json")
        if cordura:
            esc.json({"prueba_estandar": "t de Welch + BH", "contrastes": cordura}, salida / "cordura.json")

        # --- cierre
        cert.escribir_corrida(salida, sello, "", 0, volcar=esc.json)
        eventos, prohibidas = vigilante.cerrar()
        lecturas = []
        for ev in eventos:
            ruta = Path(ev["ruta"]).resolve()
            ev["declarada"] = "salida" if str(ruta).startswith(str(salida.resolve())) else "no_declarada"
            lecturas.append(ev)
        tests_rutas = [str(r) for r in (caso.get("certificado.tests", []) or [])]
        tests_codigo = cert.correr_tests(settings.root, salida, tests_rutas) if tests_rutas else 0
        if not tests_rutas:
            (salida / "tests.txt").write_text("sin pruebas declaradas por el caso\n", encoding="utf-8")
        cert.unificar_sellos(salida, sello)
        casillas = casillas_del_caso(settings, caso, salida, sello, esc, lecturas, prohibidas, heredadas, tests_codigo, conteos, cordura)
        if arbol_sucio_permitido and not sello.get("arbol_limpio"):
            casillas.append({"nombre": "arbol_limpio", "fuente": "sello_corrida.json", "ruta": salida / "sello_corrida.json",
                             "criterio": "el árbol de git estaba limpio", "valor": False, "estado": "falla"})
        certificado = cert.emitir(casillas, [str(p) for p in prohibidas])
        certificado["caso"] = caso.id
        esc.json(certificado, salida / "certificado.json")
        cert.unificar_sellos(salida, sello)
        print(f"[caso {caso.id}] certificado {certificado['estado']}: "
              + ", ".join(f"{c['nombre']}={c['estado']}" for c in certificado["casillas"]), flush=True)
    finally:
        vigilante.cerrar()


def casillas_del_caso(settings, caso: Caso, salida: Path, sello: dict, esc: _Escritor, lecturas, prohibidas,
                      heredadas, tests_codigo: int, conteos: dict, cordura: dict) -> list[dict]:
    """Núcleo genérico (entradas, sellos, corrida_unica, reproduce, tests) + bloque del caso."""
    por_nombre: dict[str, dict] = {}
    por_nombre["entradas"] = cert.casilla_entradas(salida, lecturas, heredadas)
    por_nombre["sellos"] = cert.casilla_sellos(salida, f"caso_{caso.id}")
    por_nombre["corrida_unica"] = cert.casilla_corrida_unica(salida)
    esperado = caso.get("certificado.esperado", None)
    if esperado:
        ruta = resolver(settings, str(esperado))
        if ruta.is_file():
            por_nombre["reproduce"] = cert.casilla_reproduce(salida, str(esperado), ruta, sello, esc.tsv)
        else:
            por_nombre["reproduce"] = {"nombre": "reproduce", "fuente": str(esperado), "ruta": ruta,
                                       "criterio": "las métricas esperadas existen", "valor": None, "estado": "falla"}
    por_nombre["tests"] = cert.casilla_tests(salida, tests_codigo)
    # bloque del caso
    diseno = pd.read_csv(salida / "diseno.tsv", sep="\t")
    por_nombre["diseno"] = {
        "nombre": "diseno", "fuente": "diseno.tsv", "ruta": salida / "diseno.tsv",
        "criterio": "cada muestra del SDRF tiene grupo y columna en la matriz",
        "valor": {"muestras": int(len(diseno)), "por_regla_del_caso": int(diseno.get("origen_grupo", pd.Series(dtype=str)).eq("regla_del_caso").sum())},
        "estado": "pasa" if len(diseno) else "falla",
    }
    for nombre, c in conteos.items():
        fichero = salida / f"contraste_{nombre}.tsv"
        por_nombre[nombre] = {
            "nombre": nombre, "fuente": fichero.name, "ruta": fichero,
            "criterio": "el contraste se calculó y cada proteína evaluable tiene una clase",
            "valor": {k: c.get(k) for k in ("n", "n_evaluables", "diferente", "equivalente", "indeterminada", "conflicto")},
            "estado": "pasa" if c.get("estado") == "calculado" and c.get("n_evaluables", 0) > 0 else "falla",
        }
    if cordura:
        por_nombre["cordura"] = {
            "nombre": "cordura", "fuente": "cordura.json", "ruta": salida / "cordura.json",
            "criterio": "t moderada y t de Welch ordenan igual (Spearman >= 0,9) y el log2FC coincide",
            "valor": {k: round(v["spearman_t_moderada_vs_welch"], 4) for k, v in cordura.items()},
            "estado": "pasa" if all(v["spearman_t_moderada_vs_welch"] >= 0.9 and v["max_dif_log2fc"] < 1e-9 for v in cordura.values()) else "falla",
        }
    orden = [str(n) for n in caso.get("certificado.orden", list(por_nombre))]
    casillas = [por_nombre[n] for n in orden if n in por_nombre]
    casillas += [c for n, c in por_nombre.items() if n not in orden]
    if prohibidas:
        casillas.append(cert.casilla_sin_mezcla(salida, [str(p) for p in prohibidas], "lecturas.json"))
    return casillas
