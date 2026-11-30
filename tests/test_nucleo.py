"""Núcleo genérico: SDRF, lectores, inferencia, integridad y casillas.

Estas pruebas no usan datos de ninguna cohorte. La etapa `caso` las corre
dentro de su certificado (config/casos/pxd011804.yaml, certificado.tests).
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from oncogo_crc.caso import Caso, cargar_caso, grupo_por_prefijo
from oncogo_crc.nucleo import certificado as cert
from oncogo_crc.nucleo.inferencia import contraste_no_pareado, contraste_pareado, conteo_clases
from oncogo_crc.nucleo.integridad import HuellaDistinta, comparar_huellas, exigir_huellas, sha256
from oncogo_crc.nucleo.lectores import centrar_por_mediana, leer_pg_matrix_diann, leer_protein_groups
from oncogo_crc.nucleo.mapeo_gen_unico import base, gen_unico, mapa_genes
from oncogo_crc.nucleo.sdrf import columnas_por_grupo, diseno_desde_sdrf


def _sdrf() -> pd.DataFrame:
    filas = []
    for i in range(1, 5):
        filas.append({"source name": f"s{i}", "assay name": f"Serum_CCA{i}", "factor value[disease]": "cholangiocarcinoma"})
        filas.append({"source name": f"n{i}", "assay name": f"Serum_N{i}", "factor value[disease]": "normal"})
        filas.append({"source name": f"p{i}", "assay name": f"Serum_PDF{i}", "factor value[disease]": "not available"})
    return pd.DataFrame(filas)


def test_sdrf_plantilla_renombrar_y_regla_del_caso():
    diseno = diseno_desde_sdrf(
        _sdrf(), quitar="^Serum_", plantilla_columna="LFQ intensity {muestra}",
        renombrar={"cholangiocarcinoma": "cca", "normal": "healthy"},
        asignar=[{"patron": r"^Serum_PDF\d+$", "grupo": "periductal_fibrosis"}],
    )
    assert set(diseno["grupo"]) == {"cca", "healthy", "periductal_fibrosis"}
    assert diseno.loc[diseno["muestra"].eq("Serum_CCA1"), "columna"].item() == "LFQ intensity CCA1"
    assert (diseno.loc[diseno["grupo"].eq("periductal_fibrosis"), "origen_grupo"] == "regla_del_caso").all()


def test_sdrf_sin_grupo_es_error_y_no_se_inventa():
    with pytest.raises(ValueError, match="sin grupo"):
        diseno_desde_sdrf(_sdrf())


def test_columnas_del_sdrf_tienen_que_estar_en_la_matriz():
    diseno = pd.DataFrame({"columna": ["a", "b"], "grupo": ["x", "y"]})
    assert columnas_por_grupo(diseno, ["a", "b", "c"]) == {"x": ["a"], "y": ["b"]}
    with pytest.raises(ValueError):
        columnas_por_grupo(diseno, ["a"])


def _protein_groups(tmp_path):
    tabla = pd.DataFrame({
        "Protein IDs": ["sp|P06702|S10A9_HUMAN", "P02768", "REV__X", "CON__Y", "Q1"],
        "Gene names": ["", "ALB", "", "", ""],
        "Reverse": ["", "", "+", "", ""],
        "Potential contaminant": ["", "", "", "+", ""],
        "Only identified by site": ["", "", "", "", "+"],
        "LFQ intensity A": [1024.0, 0.0, 5.0, 5.0, 5.0],
        "LFQ intensity B": [2048.0, 16.0, 5.0, 5.0, 5.0],
    })
    ruta = tmp_path / "proteinGroups.txt"
    tabla.to_csv(ruta, sep="\t", index=False)
    return ruta


def test_lector_maxquant_quita_marcas_y_no_imputa(tmp_path):
    mat, resumen = leer_protein_groups(_protein_groups(tmp_path), ["LFQ intensity A", "LFQ intensity B"])
    assert list(mat.index) == ["sp|P06702|S10A9_HUMAN", "P02768"]
    assert mat.loc["sp|P06702|S10A9_HUMAN", "LFQ intensity A"] == 10.0
    assert np.isnan(mat.loc["P02768", "LFQ intensity A"])
    assert resumen["fuera_reverse"] == 1 and resumen["fuera_potential_contaminant"] == 1
    assert resumen["fuera_only_identified_by_site"] == 1


def test_mapeo_gen_unico_sin_mapa_uniprot_usa_gene_names(tmp_path):
    mapa = mapa_genes(_protein_groups(tmp_path), None)
    assert gen_unico("P02768", mapa) == "ALB"
    assert base("sp|P06702|S10A9_HUMANProteinS100-A9OS=HomosapiensGN=S100A9PE=1SV=1") == "P06702"


def test_lector_diann_pg_matrix(tmp_path):
    ruta = tmp_path / "report.pg_matrix.tsv"
    pd.DataFrame({
        "Protein.Group": ["P1", "P2"], "Genes": ["G1", "G2"],
        "D:\\raw\\r1.mzML": [8.0, None], "D:\\raw\\r2.mzML": [16.0, 4.0],
    }).to_csv(ruta, sep="\t", index=False)
    mat, _ = leer_pg_matrix_diann(ruta, ["r1", "r2"])
    assert mat.loc["P1", "r2"] == 4.0 and np.isnan(mat.loc["P2", "r1"])


def test_centrar_por_mediana_conserva_la_escala():
    mat = pd.DataFrame({"a": [1.0, 2.0, 3.0], "b": [2.0, 3.0, 4.0]})
    centrada, medianas = centrar_por_mediana(mat)
    assert medianas == {"a": 2.0, "b": 3.0}
    assert centrada["a"].tolist() == centrada["b"].tolist() == [1.5, 2.5, 3.5]


def _matriz(semilla=7, n=60):
    rng = np.random.default_rng(semilla)
    a = rng.normal(20, 0.3, size=(n, 6))
    b = rng.normal(20, 0.3, size=(n, 6))
    a[:5] += 3.0
    mat = pd.DataFrame(np.hstack([a, b]), index=[f"P{i}" for i in range(n)],
                       columns=[f"A{i}" for i in range(6)] + [f"B{i}" for i in range(6)])
    return mat


def test_inferencia_detecta_diferencias_y_equivalencias():
    mat = _matriz()
    tabla = contraste_no_pareado(mat, [f"A{i}" for i in range(6)], [f"B{i}" for i in range(6)], lfc=0.585, alpha=0.05, nombre="x")
    clases = tabla.set_index("protein_id")["clase"]
    assert (clases.loc[[f"P{i}" for i in range(5)]] == "diferente").all()
    conteo = conteo_clases(tabla)
    assert conteo["diferente"] == 5 and conteo["equivalente"] > 30 and conteo["conflicto"] == 0


def test_inferencia_es_la_misma_que_usa_el_suero_v37():
    from oncogo_crc.v3 import suero_v32

    mat = _matriz(semilla=11)
    cols_a, cols_b = [f"A{i}" for i in range(6)], [f"B{i}" for i in range(6)]
    nucleo = contraste_no_pareado(mat, cols_a, cols_b, lfc=0.585, alpha=0.05, nombre="k4")
    suero = suero_v32._contraste(mat, cols_a, cols_b, lfc=0.585, alpha=0.05, nombre="k4")
    pd.testing.assert_frame_equal(nucleo, suero)


def test_inferencia_pareada():
    mat = _matriz(semilla=3)
    pares = [(f"A{i}", f"B{i}") for i in range(6)]
    tabla = contraste_pareado(mat, pares, lfc=0.585, alpha=0.05, nombre="p")
    assert (tabla.set_index("protein_id").loc[[f"P{i}" for i in range(5)], "clase"] == "diferente").all()


class _Ajustes:
    def __init__(self, root):
        self.root = root

    def resolve(self, rel):
        return self.root / rel


def test_huellas_se_comparan_y_detienen(tmp_path):
    (tmp_path / "results").mkdir()
    fichero = tmp_path / "results" / "x.tsv"
    fichero.write_text("a\n", encoding="utf-8")
    bueno = sha256(fichero)
    filas = comparar_huellas(_Ajustes(tmp_path), {"results/x.tsv": bueno})
    assert filas[0]["estado"] == "coincide"
    exigir_huellas(filas)
    malas = comparar_huellas(_Ajustes(tmp_path), {"results/x.tsv": "0" * 64, "results/y.tsv": bueno})
    assert [f["estado"] for f in malas] == ["distinta", "ausente"]
    with pytest.raises(HuellaDistinta):
        exigir_huellas(malas)
    with pytest.raises(HuellaDistinta):
        exigir_huellas(malas[:1])
    exigir_huellas(malas[:1], permitir_distintas=True)


def test_casillas_genericas(tmp_path):
    (tmp_path / "manifest_entradas.sha256").write_text("abc  x\n", encoding="utf-8")
    (tmp_path / "tests.txt").write_text("3 passed\n", encoding="utf-8")
    entradas = cert.casilla_entradas(tmp_path, [], [{"ruta": "x", "estado": "coincide"}])
    assert entradas["estado"] == "pasa" and entradas["valor"]["heredadas_distintas"] == []
    mala = cert.casilla_entradas(tmp_path, [], [{"ruta": "x", "estado": "distinta"}])
    assert mala["estado"] == "falla"
    assert cert.casilla_tests(tmp_path, 0)["estado"] == "pasa"
    assert cert.casilla_tests(tmp_path, 1)["estado"] == "falla"
    assert cert.casilla_sellos(tmp_path, "x")["estado"] == "falla"
    certificado = cert.emitir([entradas, cert.casilla_tests(tmp_path, 0)], [])
    assert certificado["estado"] == "publicable"
    assert cert.emitir([mala], [])["estado"] == "no_publicable"


def test_carga_de_casos_y_prefijos(tmp_path):
    crc = cargar_caso(caso="crc")
    assert isinstance(crc, Caso) and crc.id == "crc"
    demo = cargar_caso(caso="pxd011804")
    assert demo.get("tipo") == "generico"
    assert grupo_por_prefijo("D:\\x\\CP_01_DIA", crc.prefijos_grupo()) == "crc"
    assert grupo_por_prefijo("QC_01", crc.prefijos_grupo()) is None
    otro = tmp_path / "otro.yaml"
    otro.write_text(json.dumps({"id": "otro"}), encoding="utf-8")
    assert cargar_caso(caso=otro).id == "otro"
    with pytest.raises(KeyError):
        cargar_caso(caso=otro).get("cohortes.no_existe")
