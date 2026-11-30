"""El caso CRC de v4.1.0 es el mismo que v4.0.0 tenía escrito en el código.

Las constantes de abajo son copia literal de la etiqueta v4.0.0. Si
config/casos/crc.yaml cambia uno de esos valores, estas pruebas fallan.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pandas as pd

from oncogo_crc.caso import cargar_caso, grupo_por_prefijo

RAIZ = Path(__file__).resolve().parents[1]

# --- v4.0.0, copia literal ------------------------------------------------------
V400_SHA256_REPORT = "A8A5AADD74391AFEF68CF4D6C3A7D3860023101E5C92590E2E87C152A39E59E8"
V400_BYTES_REPORT = 213_313_241
V400_MUCOSA = ("CA1", "CA2", "AQP8", "SLC26A3", "CLCA4", "GUCA2A", "GUCA2B")
V400_MUCOSA_BAJA = ("CA1", "AQP8", "SLC26A3", "GUCA2A")
V400_HIGADO = ("ALB", "APOH", "CPS1", "ARG1", "CYP2E1", "FGB", "HP")
V400_H9 = ("SAA1", "LBP", "LRG1", "CEACAM5")
V400_RAI = (("BAIAP3", "O94812"), ("CEACAM5", "P06731"))
V400_PARES = {
    "crc_frente_a_colonoscopia_negativa": ("crc", "colonoscopy_negative"),
    "crc_frente_a_sanos": ("crc", "healthy"),
    "colonoscopia_negativa_frente_a_sanos": ("colonoscopy_negative", "healthy"),
}
V400_SUFIJOS = {"P": "primary", "M": "liver_metastasis", "N": "mucosa"}
V400_PATRON = r"(CRC\d+)([PMN])\b"
V400_ENTRADAS = (
    "data/raw/plasma/DIA-NN_report.tsv",
    "results/certified/cptac_unshared_treat.tsv",
    "results/certified/inference_audit.json",
    "results/certification/certificado_resumen.json",
    "metadata/gene_ontology/go_gene_long.tsv",
    "metadata/protein_id_maps/gene_uniprot_human_reviewed_bulk.tsv",
    "data/raw/pride/Cohort1_proteinGroups.txt",
    "external/hpa/hpa_concentracion_sangre.tsv",
    "external/modelos/h7_esm2_embeddings.tsv",
    "external/modelos/h7_esm2_embeddings.tsv.sello.json",
    "external/modelos/h7_esm2_omitidas.tsv",
    "external/modelos/h7_esm2_omitidas.tsv.sello.json",
    "config/preregistro_v3.yaml",
    "config/config.yaml",
    "config/entradas_v3_7.yaml",
    "config/esperado_v3_7.tsv",
)
V400_CRUDO = r"(CP|CN|HC)_\d{2}_DIA\.raw"
V400_PRIDE_BYTES = {
    "CN_01_DIA.raw": 1049764670,
    "CN_08_DIA.raw": 1000697970,
    "CN_16_DIA.raw": 1205043346,
    "CP_18_DIA.raw": 1226017242,
    "HC_17_DIA.raw": 1065175806,
    "HC_20_DIA.raw": 1088171988,
}
V400_TMT = {"condition_column": "condition", "group_a": "tumor", "group_b": "normal",
            "participant_col": "participant_id", "family": "unshared_log_ratio",
            "family_sens": "log_ratio", "cptac": "cptac_colorectal", "pride": "pride_crc_meta"}


def test_constantes_del_caso_son_las_de_v400():
    from oncogo_crc.stages import v3_3_controles, v3_3_tejido
    from oncogo_crc.utils import dia_nn_plasma
    from oncogo_crc.v3 import cierre_v37, etiquetas, h9, suero_v32

    assert dia_nn_plasma.SHA256_REPORT == V400_SHA256_REPORT
    assert dia_nn_plasma.BYTES_REPORT == V400_BYTES_REPORT
    assert v3_3_tejido.MUCOSA == V400_MUCOSA
    assert v3_3_tejido.HIGADO == V400_HIGADO
    assert v3_3_controles.MUCOSA_BAJA == V400_MUCOSA_BAJA
    assert h9.PROTEINAS == V400_H9
    assert cierre_v37.OBJETIVOS_RAI == V400_RAI
    assert suero_v32.PARES == V400_PARES and list(suero_v32.PARES) == list(V400_PARES)
    assert etiquetas.SUFIJO_A_TEJIDO == V400_SUFIJOS
    assert etiquetas._COLUMNA.pattern == V400_PATRON
    assert etiquetas.CONTRASTE_PRINCIPAL == ("primary", "mucosa")
    assert cierre_v37.ENTRADAS[:16] == V400_ENTRADAS
    assert cierre_v37.ENTRADAS[16:] == ("config/casos/crc.yaml",)


def test_crudos_y_clases_del_ml_son_los_de_v400():
    from oncogo_crc.stages import v3_5_preanalitica
    from oncogo_crc.v3 import ml_suero

    assert v3_5_preanalitica._CRUDO.pattern == V400_CRUDO
    assert v3_5_preanalitica._PRIDE_BYTES == V400_PRIDE_BYTES
    assert (ml_suero.N_POR_CLASE, ml_suero.PREFIJO_POSITIVA, ml_suero.PREFIJO_NEGATIVA) == (20, "CP_", "CN_")


def test_contraste_tmt_del_caso_es_el_de_v400():
    tmt = cargar_caso(caso="crc").get("cohortes.tejido_tmt")
    assert tmt["columna_condicion"] == V400_TMT["condition_column"]
    assert (tmt["grupo_a"], tmt["grupo_b"]) == (V400_TMT["group_a"], V400_TMT["group_b"])
    assert tmt["pareado_por"] == V400_TMT["participant_col"]
    assert (tmt["familia"], tmt["familia_sensibilidad"]) == (V400_TMT["family"], V400_TMT["family_sens"])
    assert (tmt["dataset"], tmt["replica"]) == (V400_TMT["cptac"], V400_TMT["pride"])


def test_prefijos_y_sdrf_dan_los_mismos_60_grupos():
    """Los 60 runs del report sellado (results/v3_7/report_runs.tsv) por prefijo y por SDRF."""
    caso = cargar_caso(caso="crc")
    runs = pd.read_csv(RAIZ / "results" / "v3_7" / "report_runs.tsv", sep="\t", dtype=str)["Run"].tolist()
    sdrf = pd.read_csv(RAIZ / caso.get("cohortes.suero_dia.sdrf"), sep="\t", dtype=str)
    por_sdrf = dict(zip(sdrf["assay name"], sdrf["factor value[grupo]"], strict=True))
    por_prefijo = {run: grupo_por_prefijo(run, caso.prefijos_grupo()) for run in runs}
    assert len(runs) == 60 and por_prefijo == por_sdrf
    assert pd.Series(por_prefijo).value_counts().to_dict() == {"colonoscopy_negative": 20, "crc": 20, "healthy": 20}


def test_metadata_de_corridas_igual_que_v400():
    from oncogo_crc.utils.dia_nn_plasma import build_plasma_metadata_for_pxd055218_runs

    runs = ["D:\\x\\CP_01_DIA", "CN_02_DIA", "Normal_03_DIA", "QC_pool", "Run", ""]
    meta = build_plasma_metadata_for_pxd055218_runs(runs)
    assert meta.to_dict("records") == [
        {"sample_id": "CN_02_DIA", "condition": "colonoscopy_negative", "batch": "PXD055218"},
        {"sample_id": "D:\\x\\CP_01_DIA", "condition": "crc", "batch": "PXD055218"},
        {"sample_id": "Normal_03_DIA", "condition": "healthy", "batch": "PXD055218"},
    ]


def test_las_casillas_se_rederivan_de_la_corrida_sellada(tmp_path):
    """casillas_de_esta_corrida sobre la carpeta sellada results/v3_7 reproduce el certificado.

    Es la prueba de las casillas que la ejecución genera de verdad: 22 nombres,
    fuentes y criterios iguales y, salvo corrida_unica (otro pid), el mismo
    estado y el mismo valor que certificado.json.
    """
    from oncogo_crc.settings import load_settings
    from oncogo_crc.v3.cierre_v37 import casillas_de_esta_corrida, emitir
    from oncogo_crc.v3.prereg import PreregistroV3

    salida = tmp_path / "results" / "v3_7"
    shutil.copytree(RAIZ / "results" / "v3_7", salida)
    sellado = json.loads((salida / "certificado.json").read_text(encoding="utf-8"))
    # La corrida arma las casillas antes de escribir certificado.json y su sello.
    (salida / "certificado.json").unlink()
    (salida / "certificado.json.sello.json").unlink()
    lecturas = json.loads((salida / "lecturas_v3_7.json").read_text(encoding="utf-8"))["lecturas"]
    settings = load_settings(RAIZ, data_workspace=tmp_path)
    sello = json.loads((salida / "sello_corrida.json").read_text(encoding="utf-8"))
    cajas = casillas_de_esta_corrida(salida, settings, PreregistroV3(RAIZ), [], lecturas, 0, sello)
    nuevo = emitir(cajas, [])
    caso = cargar_caso(caso="crc")
    nombres = [c["nombre"] for c in nuevo["casillas"]]
    assert nombres == [c["nombre"] for c in sellado["casillas"]] == caso.get("certificado.orden")
    assert len(nombres) == 22
    assert set(caso.get("certificado.nucleo")) | set(caso.get("certificado.caso")) == set(nombres)
    for viejo, actual in zip(sellado["casillas"], nuevo["casillas"], strict=True):
        assert (actual["fuente"], actual["criterio"]) == (viejo["fuente"], viejo["criterio"]), viejo["nombre"]
        if viejo["nombre"] == "corrida_unica":
            continue
        assert actual["estado"] == viejo["estado"], viejo["nombre"]
        assert json.dumps(actual["valor"], sort_keys=True, default=str) == json.dumps(viejo["valor"], sort_keys=True, default=str), viejo["nombre"]


def test_la_casilla_entradas_falla_si_el_contraste_heredado_no_es_el_sellado(tmp_path):
    from oncogo_crc.v3.cierre_v37 import casillas_de_esta_corrida
    from oncogo_crc.settings import load_settings
    from oncogo_crc.v3.prereg import PreregistroV3

    salida = tmp_path / "results" / "v3_7"
    shutil.copytree(RAIZ / "results" / "v3_7", salida)
    settings = load_settings(RAIZ, data_workspace=tmp_path)
    heredadas = [{"ruta": "results/certified/cptac_unshared_treat.tsv", "estado": "distinta"}]
    cajas = casillas_de_esta_corrida(salida, settings, PreregistroV3(RAIZ), [], [], 0, {}, heredadas)
    entradas = next(c for c in cajas if c["nombre"] == "entradas")
    assert entradas["estado"] == "falla"
    assert entradas["valor"]["heredadas_distintas"] == ["results/certified/cptac_unshared_treat.tsv"]


def test_v3_7_compara_la_huella_del_contraste_antes_de_calcular(tmp_path, monkeypatch):
    """Con un cptac_unshared_treat.tsv que no es el sellado, la etapa se detiene."""
    from oncogo_crc.nucleo.integridad import HuellaDistinta
    from oncogo_crc.settings import load_settings
    from oncogo_crc.stages import v3_7

    for rel in ("results/certified/cptac_unshared_treat.tsv", "results/certified/inference_audit.json",
                "results/certification/certificado_resumen.json"):
        destino = tmp_path / rel
        destino.parent.mkdir(parents=True, exist_ok=True)
        destino.write_text("no es el sellado\n", encoding="utf-8")
    monkeypatch.delenv("ONCOGO_DATA_DIR", raising=False)
    monkeypatch.delenv("ONCOGO_PERMITIR_CONTRASTE_RECALCULADO", raising=False)
    settings = load_settings(RAIZ, data_workspace=tmp_path)
    try:
        v3_7.run(settings)
    except HuellaDistinta as exc:
        assert "no es la sellada" in str(exc)
    else:  # pragma: no cover
        raise AssertionError("la etapa siguió con un contraste heredado distinto")
