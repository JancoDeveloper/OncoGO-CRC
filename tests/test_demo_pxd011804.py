"""Demo de portabilidad: la etapa genérica `caso` sobre datos reales de PXD011804.

Subconjunto fijo del proteinGroups.txt público de PRIDE (PXD011804, CC0):
46 grupos de proteínas (40 válidos y 2 Reverse, 2 contaminantes y 2 sólo por
sitio) y las 30 columnas LFQ. Está en tests/datos/pxd011804, fijado por SHA-256.
El caso es config/casos/pxd011804.yaml con sólo la ruta de la matriz cambiada:
no se toca código para correrlo.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest
import yaml

RAIZ = Path(__file__).resolve().parents[1]
SUBCONJUNTO = RAIZ / "tests" / "datos" / "pxd011804" / "proteinGroups_subconjunto.txt"
SHA256_SUBCONJUNTO = "17e159fa9dd26298b73f1bbc36715a8c639eab82a225be46345a2bcb4e2208f1"
# Cifras de este subconjunto con el núcleo de v4.1.0; la casilla reproduce las compara.
ESPERADO = [
    ("filas_finales", "40", "matriz.json", "filas_finales", "0"),
    ("proteinas_con_gen_unico", "29", "matriz.json", "proteinas_con_gen_unico", "0"),
    ("cca_sanos_n_evaluables", "25", "contrastes.json", "contrastes.cca_frente_a_sanos.n_evaluables", "0"),
    ("cca_sanos_diferente", "0", "contrastes.json", "contrastes.cca_frente_a_sanos.diferente", "0"),
    ("cca_sanos_equivalente", "6", "contrastes.json", "contrastes.cca_frente_a_sanos.equivalente", "0"),
]


def preparar_caso(tmp_path: Path, sha256_matriz: str = SHA256_SUBCONJUNTO) -> Path:
    datos = yaml.safe_load((RAIZ / "config" / "casos" / "pxd011804.yaml").read_text(encoding="utf-8"))
    sdrf = datos["diseno"]["sdrf"]
    datos["id"] = "pxd011804_subconjunto"
    datos["matriz"]["ruta"] = str(SUBCONJUNTO)
    datos["anotacion"]["mapa_uniprot"] = str(RAIZ / "metadata" / "protein_id_maps" / "gene_uniprot_human_reviewed_bulk.tsv")
    esperado = tmp_path / "esperado.tsv"
    filas = ["metrica\tvalor\tfichero\tcampo\ttolerancia"]
    filas += ["\t".join(fila) for fila in ESPERADO]
    esperado.write_text("\n".join(filas) + "\n", encoding="utf-8")
    datos["certificado"]["esperado"] = str(esperado)
    datos["certificado"]["tests"] = []
    datos["entradas"] = [str(SUBCONJUNTO), sdrf, str(esperado)]
    datos["entradas_heredadas"] = {str(SUBCONJUNTO): sha256_matriz, sdrf: datos["entradas_heredadas"][sdrf]}
    ruta = tmp_path / "pxd011804_subconjunto.yaml"
    datos["preregistro"] = str(ruta)
    ruta.write_text(yaml.safe_dump(datos, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return ruta


def correr(tmp_path: Path, monkeypatch, **kw) -> Path:
    from oncogo_crc.settings import load_settings
    from oncogo_crc.stages import caso as etapa

    # El árbol de trabajo puede estar sucio mientras se desarrolla; la demo real lo exige limpio.
    monkeypatch.setattr(etapa, "exigir_arbol_limpio", lambda _sello: None)
    monkeypatch.delenv("ONCOGO_DATA_DIR", raising=False)
    trabajo = tmp_path / "ws"
    trabajo.mkdir()
    settings = load_settings(RAIZ, data_workspace=trabajo, caso=str(preparar_caso(tmp_path, **kw)))
    etapa.run(settings)
    return trabajo / "results" / "casos" / "pxd011804_subconjunto"


def test_el_subconjunto_es_el_fijado():
    from oncogo_crc.nucleo.integridad import sha256

    assert sha256(SUBCONJUNTO) == SHA256_SUBCONJUNTO


def test_la_demo_corre_solo_con_configuracion(tmp_path, monkeypatch):
    salida = correr(tmp_path, monkeypatch)
    certificado = json.loads((salida / "certificado.json").read_text(encoding="utf-8"))
    estados = {c["nombre"]: c["estado"] for c in certificado["casillas"]}
    assert list(estados) == ["entradas", "sellos", "corrida_unica", "diseno", "cca_frente_a_sanos",
                             "cca_frente_a_fibrosis", "fibrosis_frente_a_sanos", "cordura", "reproduce", "tests"]
    assert certificado["estado"] == "publicable", estados
    diseno = pd.read_csv(salida / "diseno.tsv", sep="\t")
    assert diseno["grupo"].value_counts().to_dict() == {"cca": 10, "periductal_fibrosis": 10, "healthy": 10}
    matriz = json.loads((salida / "matriz.json").read_text(encoding="utf-8"))
    assert (matriz["fuera_reverse"], matriz["fuera_potential_contaminant"], matriz["fuera_only_identified_by_site"]) == (2, 4, 0)  # en orden: un grupo sólo se cuenta en el primer filtro que lo saca
    tabla = pd.read_csv(salida / "contraste_cca_frente_a_sanos.tsv", sep="\t").set_index("uniprot")
    assert tabla.loc["P06702", "gen_unico"] == "S100A9"
    assert tabla.loc["P06702", "log2fc"] > 0
    assert set(tabla["clase"]) <= {"diferente", "equivalente", "indeterminada", "conflicto"}


def test_una_matriz_distinta_detiene_la_demo(tmp_path, monkeypatch):
    from oncogo_crc.nucleo.integridad import HuellaDistinta

    with pytest.raises(HuellaDistinta):
        correr(tmp_path, monkeypatch, sha256_matriz="0" * 64)
