"""Corrida v3.7. Recalcula cada pieza en results/v3_7/ y no abre corridas anteriores."""

from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

import pandas as pd

from oncogo_crc.caso import caso_de
from oncogo_crc.nucleo.integridad import comparar_huellas, exigir_huellas
from oncogo_crc.settings import Settings
from oncogo_crc.v3.prereg import PreregistroV3
from oncogo_crc.stages import v3_3_controles, v3_3_ml, v3_3_suero, v3_3_tejido, v3_4
from oncogo_crc.stages.v3_5 import _numeros_v1
from oncogo_crc.stages.v3_5_preanalitica import ejecutar as preanalitica
from oncogo_crc.stages.v3_6_report import rutas_limpias
from oncogo_crc.utils.sello import exigir_arbol_limpio, escribir_sello, hacer_sello
from oncogo_crc.v3.cierre_v37 import (
    auditar_rai,
    casillas_de_esta_corrida,
    construir_manifiesto,
    correr_tests,
    ejecutar_explicacion,
    ejecutar_go,
    ejecutar_priorizacion,
    emitir,
    escribir_corrida,
    exigir_carpeta_inicial,
    marcar_declaradas,
    unificar_sellos,
    version_trfp,
)
from oncogo_crc.v3 import h5, h6, h7, h8, h9, h10, triangulacion
from oncogo_crc.v3.salida import activar_corrida_limpia, carpeta_v37, cerrar_corrida_limpia, volcar_json, volcar_tsv
from oncogo_crc.v3.vigilante import activar as activar_vigilante
from oncogo_crc.v3.vigilante import cerrar as cerrar_vigilante
from oncogo_crc.v3.vigilante import excepciones_de


def _pieza(nombre: str, funcion):
    inicio = time.perf_counter()
    print(f"[v3.7] {nombre}", flush=True)
    resultado = funcion()
    print(f"[v3.7] {nombre} en {time.perf_counter() - inicio:.1f} s", flush=True)
    return resultado


def _con_ic(origen: Path, destino: Path, sello: dict) -> None:
    tabla = pd.read_csv(origen, sep="\t")
    if "se" in tabla.columns and "log2fc" in tabla.columns:
        se = pd.to_numeric(tabla["se"], errors="coerce")
        efecto = pd.to_numeric(tabla["log2fc"], errors="coerce")
        tabla["ic95_bajo"] = efecto - 1.96 * se
        tabla["ic95_alto"] = efecto + 1.96 * se
    volcar_tsv(tabla, destino, sello)


def _celda(path: Path) -> dict:
    tabla = pd.read_csv(path, sep="\t")
    return {
        "n": int(len(tabla)),
        "diferente": int(tabla["clase"].eq("diferente").sum()),
        "equivalente": int(tabla["clase"].eq("equivalente").sum()),
        "indeterminada": int(tabla["clase"].eq("indeterminada").sum()),
    }


def _alias(origen: Path, destino: Path, sello: dict | None = None) -> None:
    if origen.is_file() and origen.resolve() != destino.resolve():
        destino.write_bytes(origen.read_bytes())
        if sello is not None:
            from oncogo_crc.utils.sello import escribir_sello
            escribir_sello(destino.with_name(destino.name + ".sello.json"), sello)


def _procedencia(salida: Path, sello: dict, eventos: list[dict]) -> None:
    escritos = set()
    for evento in eventos:
        modo = str(evento.get("modo") or "")
        if any(flag in modo for flag in ("w", "a", "+")):
            escritos.add(Path(evento["ruta"]).resolve())
    filas = []
    for path in sorted(p for p in salida.iterdir() if p.is_file() and not p.name.startswith("._")):
        filas.append({
            "fichero": path.name,
            "origen": "recalculado_v3_7" if path.resolve() in escritos else "no_escrito_en_esta_corrida",
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        })
    volcar_json({"ficheros": filas}, salida / "procedencia.json", sello)


def _report_y_union(settings: Settings, salida: Path, sello: dict) -> None:
    """Pares reales del report y unión solo donde el nombre del run coincide con el crudo."""
    reporte = settings.resolve("data/raw/plasma/DIA-NN_report.tsv")
    pares = pd.read_csv(reporte, sep="\t", usecols=["File.Name", "Run"], dtype=str).drop_duplicates()
    volcar_tsv(pares, salida / "report_runs.tsv", sello)
    runs = set(pares["Run"].astype(str))
    calidad = pd.read_csv(salida / "suero_calidad_muestra.tsv", sep="\t", usecols=["sample_id"], dtype=str)
    raws = settings.resolve("data/raw/plasma/pxd055218_raw")
    filas = []
    for sample_id in calidad["sample_id"].astype(str):
        crudo = f"{sample_id}.raw"
        if sample_id in runs and (raws / crudo).is_file():
            filas.append({"crudo": crudo, "sample_id": sample_id, "evidencia": "run_del_report", "verificada": "true"})
        else:
            filas.append({"crudo": "", "sample_id": sample_id, "evidencia": "el report no nombra ese crudo", "verificada": "false"})
    volcar_tsv(pd.DataFrame(filas), salida / "union_crudos_calidad.tsv", sello)
    origen = settings.root / "results" / "v3_7" / "crudos_integridad.tsv"
    if origen.is_file():
        tabla = pd.read_csv(origen, sep="\t", dtype=str).fillna("")
        meta = settings.resolve("external/pxd055218_metadata")
        fechas = []
        legibles = []
        for nombre in tabla["crudo"].astype(str):
            ruta = meta / f"{Path(nombre).stem}.json"
            fecha = ""
            if ruta.is_file():
                payload = json.loads(ruta.read_text(encoding="utf-8"))
                for item in payload.get("FileProperties") or []:
                    if item.get("name") == "Content Creation Date":
                        fecha = str(item.get("value") or "")
            fechas.append(fecha)
            legibles.append("true" if fecha else "false")
        if "legible_trfp" in tabla.columns:
            tabla = tabla.drop(columns=["legible_trfp"])
        tabla["metadato_trfp_con_fecha"] = legibles
        tabla["version_trfp"] = version_trfp(settings)
        tabla["fecha_creacion"] = fechas
        tabla["metodo_fecha"] = ["trfp" if fecha else "" for fecha in fechas]
        volcar_tsv(tabla, salida / "crudos_integridad.tsv", sello)


class FaltanInsumos(RuntimeError):
    """La corrida completa necesita los crudos de PXD055218 y external/ del disco de datos."""


def _faltan_insumos(settings: Settings) -> list[str]:
    """Insumos sin los que preanalítica, H6, H10, explicación y priorización no se pueden calcular."""
    from oncogo_crc.stages.v3_5_preanalitica import contar_crudos

    faltan = []
    crudos = settings.resolve("data/raw/plasma/pxd055218_raw")
    validos, _apple = contar_crudos([p.name for p in crudos.iterdir()] if crudos.is_dir() else [])
    if len(validos) < 60:
        faltan.append(f"{crudos}: {len(validos)} de 60 crudos .raw de PXD055218 (65,56 GB)")
    for rel in (
        "external/pxd055218_metadata",
        "external/referencia_unicelular/estado.json",
        "external/referencia_unicelular/crudos/rna_single_cell_type.tsv",
        "external/hpa/blood_pea_disease_de.tsv.zip",
    ):
        if not settings.resolve(rel).exists():
            faltan.append(rel)
    return faltan


def _exigir_insumos_completos(settings: Settings) -> None:
    if os.environ.get("ONCOGO_V37_PARCIAL") == "1":
        return
    faltan = _faltan_insumos(settings)
    if faltan:
        raise FaltanInsumos(
            "la corrida v3_7 completa necesita el disco de datos (--data-dir u ONCOGO_DATA_DIR); faltan: "
            + "; ".join(faltan)
            + ". Para correr solo las piezas que no dependen de ellos: ONCOGO_V37_PARCIAL=1 (no emite certificado)."
        )


def run(settings: Settings) -> None:
    prereg = PreregistroV3(settings.root)
    salida = carpeta_v37(settings)
    salida.mkdir(parents=True, exist_ok=True)
    exigir_carpeta_inicial(salida)
    manifiesto = construir_manifiesto(settings, salida)
    # El contraste TMT y los otros dos ficheros v1 se heredan: aquí se COMPARA
    # su SHA-256 con el sellado (crc.yaml, entradas_heredadas). En v4.0.0 solo
    # se registraba en el manifiesto.
    heredadas = comparar_huellas(settings, caso_de(settings).entradas_heredadas())
    exigir_huellas(heredadas, permitir_distintas=os.environ.get("ONCOGO_PERMITIR_CONTRASTE_RECALCULADO") == "1")
    sello = hacer_sello(settings.root, etapa="v3_7", manifest=manifiesto)
    exigir_arbol_limpio(sello)
    _exigir_insumos_completos(settings)
    escribir_sello(manifiesto.with_name(manifiesto.name + ".sello.json"), sello)
    escribir_corrida(salida, sello, time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), None)
    tokens = activar_corrida_limpia(salida)
    activar_vigilante(excepciones_de(settings.root / "config" / "entradas_v3_7.yaml"), version="v3_7")
    manifiesto.write_bytes(manifiesto.read_bytes())
    try:
        _pieza("tejido", lambda: v3_3_tejido.run(settings))
        _pieza("suero", lambda: v3_3_suero.run(settings))
        def controles_base():
            filas = v3_3_controles._genes_bajos(settings, salida)
            filas.append(v3_3_controles._permutacion(settings, prereg))
            filas.extend(v3_3_controles._suero(salida))
            tabla = pd.DataFrame(filas)
            volcar_tsv(tabla, salida / "controles.tsv", sello)
            fallos = int(tabla["pasa"].eq("falla").sum()) if "pasa" in tabla.columns else 0
            volcar_json({"estado": "calculado", "n_fallos": fallos}, salida / "controles.json", sello)
            return fallos
        _pieza("controles", controles_base)
        controles = _pieza("controles_tejido", lambda: v3_4._controles(settings, salida, sello, prereg))
        volcar_json(controles, salida / "controles_tejido.json", sello)
        _pieza("ml", lambda: v3_3_ml.run(settings))
        _alias(salida / "ml_suero_modelos.tsv", salida / "ml_modelos.tsv", sello)
        _con_ic(salida / "k4_crc_frente_a_colonoscopia_negativa.tsv", salida / "suero_k4_crc_cn.tsv", sello)
        _con_ic(salida / "k4_crc_frente_a_sanos.tsv", salida / "suero_k4_crc_sanos.tsv", sello)
        _con_ic(salida / "k4_colonoscopia_negativa_frente_a_sanos.tsv", salida / "suero_k4_cn_sanos.tsv", sello)
        celda = _celda(salida / "suero_k4_crc_cn.tsv")
        controles_suero = json.loads((salida / "suero_controles.json").read_text(encoding="utf-8"))
        volcar_json({"celda_preregistrada": celda, "controles": controles_suero.get("controles"), "n_grupos_en_matriz_principal": controles_suero.get("n_grupos_en_matriz_principal")}, salida / "suero_embudo.json", sello)
        _alias(salida / "k7_control_tecnico.json", salida / "suero_calidad.json", sello)
        modelos = pd.read_csv(salida / "ml_modelos.tsv", sep="\t")
        m2 = modelos.loc[modelos["modelo"].eq("M2_proteinas_principal")].iloc[0]
        volcar_json({"modelo": "M2_proteinas_principal", "auc_oof_media": float(m2["auc_oof_media"]), "versiones": {"M2_proteinas_principal": {"auc_oof_media": float(m2["auc_oof_media"])}}}, salida / "ml_celda_preregistrada.json", sello)
        multi = _pieza("multiverso", lambda: v3_4._multiverso(settings, salida, sello, prereg))
        _alias(salida / "multiverso_suero_v3_4.tsv", salida / "multiverso_suero.tsv", sello)
        _alias(salida / "multiverso_ml_v3_4.tsv", salida / "multiverso_ml.tsv", sello)
        _alias(salida / "multiverso_v3_4.json", salida / "multiverso.json", sello)
        suero_mv = pd.read_csv(salida / "multiverso_suero.tsv", sep="\t")
        con_diferencias = suero_mv.loc[pd.to_numeric(suero_mv["diferente"], errors="coerce").fillna(0).gt(0)]
        resumen = {
            "n_celdas_suero": int(len(suero_mv)),
            "n_celdas_ml": int(len(pd.read_csv(salida / "multiverso_ml.tsv", sep="\t"))),
            "n_r1": 2,
            "n_con_diferente": int(len(con_diferencias)),
            "contaminantes_de_las_celdas_con_diferente": sorted(con_diferencias["contaminantes"].astype(str).unique().tolist()),
        }
        volcar_json(resumen, salida / "multiverso_resumen.json", sello)
        _pieza("h5", lambda: h5.ejecutar(settings, salida, sello, prereg))
        _pieza("h6", lambda: h6.ejecutar(settings, salida, sello))
        base = int(prereg.get("enmienda_v3_2.semillas.base"))
        h7_payload = _pieza("h7", lambda: h7.ejecutar(
            settings, salida, sello, prereg,
            semilla=base + int(prereg.get("enmienda_v3_4.semillas.desplazamientos.h7_modelo_v3_4")),
            semilla_b=base + int(prereg.get("enmienda_v3_4.semillas.desplazamientos.h7_bootstrap_v3_4")),
        ))
        antes = dict(h7_payload.get("por_recurso") or {})
        h7_payload = v3_4._enriquecer_h7(salida, sello, prereg, h7_payload)
        for clave, valor in antes.items():
            if valor.get("estado") != "no_disponible":
                h7_payload["por_recurso"][clave] = valor
        volcar_json(h7_payload, salida / "h7_visibilidad_en_sangre.json", sello)
        _pieza("h8", lambda: h8.ejecutar(settings, salida, sello))
        _pieza("h9", lambda: h9.ejecutar(settings, salida, sello, prereg))
        _pieza("h10", lambda: h10.ejecutar(settings, salida, sello, prereg))
        _pieza("report_y_union", lambda: _report_y_union(settings, salida, sello))
        pre = _pieza("preanalitica", lambda: preanalitica(settings, salida, sello, prereg, cierre=True))
        volcar_json(pre, salida / "preanalitica.json", sello)
        universo = pd.read_csv(settings.resolve("results/certified/cptac_unshared_treat.tsv"), sep="\t", usecols=["protein_id"])
        genes = universo["protein_id"].astype(str).str.upper().drop_duplicates().tolist()
        tri = _pieza("triangulacion", lambda: triangulacion.ejecutar(settings, salida, sello, prereg, universo=genes))
        _alias(salida / "triangulacion_v3_5.tsv", salida / "triangulacion.tsv", sello)
        _alias(salida / "triangulacion_v3_5.json", salida / "triangulacion.json", sello)
        _pieza("go", lambda: ejecutar_go(settings, salida, sello))
        _pieza("explicacion", lambda: ejecutar_explicacion(settings, salida, sello, prereg))
        _pieza("priorizacion", lambda: ejecutar_priorizacion(settings, salida, sello))
        traza = pd.read_csv(salida / "suero_trazabilidad_grupos.tsv", sep="\t")
        matriz = pd.read_csv(salida / "suero_matriz_principal.tsv", sep="\t", usecols=["protein_id"])
        celda_genes = pd.read_csv(salida / "k4_genes_maxlfq_crc_frente_a_colonoscopia_negativa.tsv", sep="\t", usecols=["protein_id"])
        volcar_tsv(auditar_rai(traza, matriz, celda_genes), salida / "auditoria_rai2025.tsv", sello)
        sec = _pieza("secuencia", lambda: v3_4._secuencia(salida, sello))
        volcar_json(sec, salida / "secuencia.json", sello)
        v1 = _numeros_v1(settings)
        volcar_json(v1, salida / "regresion_v1.json", sello)
        def segunda_m2() -> bool:
            from oncogo_crc.v3.ml_suero import evaluar, matrices_de_suero
            from oncogo_crc.v3.suero_v32 import semilla_v33
            bloques = matrices_de_suero(
                pd.read_csv(salida / "suero_matriz_principal.tsv", sep="\t"),
                pd.read_csv(salida / "suero_matriz_humana_fdr.tsv", sep="\t"),
                pd.read_csv(salida / "suero_calidad_muestra.tsv", sep="\t"),
                prereg,
            )
            x, y, tipo = bloques["M2_proteinas_principal"]
            segunda = evaluar(x, y, semilla_v33(prereg, "ml_cv"), semilla_v33(prereg, "ml_permutacion"), tipo)
            return abs(float(segunda["auc_oof_media"]) - float(m2["auc_oof_media"])) < 1e-12
        determinismo_ok = _pieza("determinismo_m2", segunda_m2)
        volcar_json({"pasa": bool(determinismo_ok), "pieza": "M2_proteinas_principal"}, salida / "determinismo.json", sello)
        escribir_corrida(salida, sello, "", 0)
        eventos, prohibidas = cerrar_vigilante()
        eventos = marcar_declaradas(eventos, manifiesto, salida)
        relativas = []
        for evento in eventos:
            texto = str(evento["ruta"]).replace("\\", "/")
            marca = texto.lower().find("/results/")
            relativa = texto[marca + 1:] if marca >= 0 else Path(texto).name
            relativas.append({"ruta": relativa, "clase": evento["clase"], "declarada": evento.get("declarada", "no_declarada")})
        prohibidas_rel = []
        for ruta in prohibidas:
            texto = str(ruta).replace("\\", "/")
            marca = texto.lower().find("/results/")
            prohibidas_rel.append(texto[marca + 1:] if marca >= 0 else Path(texto).name)
        volcar_json({"lecturas": relativas, "prohibidas": prohibidas_rel}, salida / "lecturas_v3_7.json", sello)
        _procedencia(salida, sello, eventos)
        if not rutas_limpias(salida):
            raise RuntimeError("una salida contiene una ruta local")
        tests_codigo = _pieza("tests", lambda: correr_tests(settings.root, salida))
        unificar_sellos(salida, sello)
        cajas = casillas_de_esta_corrida(salida, settings, prereg, prohibidas_rel, relativas, tests_codigo, sello, heredadas)
        certificado = emitir(cajas, prohibidas_rel)
        volcar_json(certificado, salida / "certificado.json", sello)
        unificar_sellos(salida, sello)
        print(f"[v3.7] certificado {certificado['estado']}", flush=True)
        if multi is None or tri is None or controles is None or v1 is None:
            pass
    finally:
        cerrar_corrida_limpia(tokens)
        cerrar_vigilante()
