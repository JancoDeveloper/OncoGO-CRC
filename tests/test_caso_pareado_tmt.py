"""Un diseño pareado tipo TMT (tumor/normal del mismo participante) corre sólo con configuración.

Datos sintéticos: la prueba es del núcleo, no de una cohorte. 8 participantes,
30 proteínas en log2; las 5 primeras suben 2 en el tumor.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from oncogo_crc.nucleo.integridad import sha256
from oncogo_crc.nucleo.sdrf import diseno_desde_sdrf, pares_por_participante

RAIZ = Path(__file__).resolve().parents[1]


def _datos(tmp_path: Path) -> tuple[Path, Path]:
    rng = np.random.default_rng(7)
    participantes = [f"P{i:02d}" for i in range(8)]
    sdrf = pd.DataFrame(
        [{"source name": p, "assay name": f"{p}_{t}", "characteristics[individual]": p, "factor value[disease]": t}
         for p in participantes for t in ("tumor", "normal")]
    )
    base = rng.normal(0, 1, size=(30, 1))
    columnas = {}
    for p in participantes:
        efecto = rng.normal(0, 0.3, size=(30, 1))
        columnas[f"{p}_normal"] = (base + efecto + rng.normal(0, 0.1, size=(30, 1))).ravel()
        tumor = base + efecto + rng.normal(0, 0.1, size=(30, 1))
        tumor[:5] += 2.0
        columnas[f"{p}_tumor"] = tumor.ravel()
    mat = pd.DataFrame(columnas, index=[f"PROT{i:02d}" for i in range(30)]).rename_axis("protein_id").reset_index()
    ruta_sdrf, ruta_mat = tmp_path / "tmt.sdrf.tsv", tmp_path / "tmt_log2.tsv"
    sdrf.to_csv(ruta_sdrf, sep="\t", index=False)
    mat.to_csv(ruta_mat, sep="\t", index=False)
    return ruta_sdrf, ruta_mat


def test_pares_por_participante():
    sdrf = pd.DataFrame({"assay name": ["a1", "b1", "a2", "b2", "a3"], "factor value[disease]": ["t", "n", "t", "n", "t"],
                         "characteristics[individual]": ["1", "1", "2", "2", "3"]})
    diseno = diseno_desde_sdrf(sdrf, columna_participante="characteristics[individual]")
    assert pares_por_participante(diseno, "t", "n") == [("a1", "b1"), ("a2", "b2")]


def test_caso_pareado_tmt_solo_con_configuracion(tmp_path, monkeypatch):
    from oncogo_crc.settings import load_settings
    from oncogo_crc.stages import caso as etapa

    ruta_sdrf, ruta_mat = _datos(tmp_path)
    caso = {
        "id": "tmt_sintetico", "tipo": "generico", "plataforma": "tmt_log_ratio",
        "matriz": {"formato": "matriz_log2_tsv", "ruta": str(ruta_mat), "id_columna": "protein_id"},
        "diseno": {"sdrf": str(ruta_sdrf), "columna_grupo": "factor value[disease]",
                   "columna_participante": "characteristics[individual]"},
        "analisis": {"normalizacion": "ninguna", "alpha": 0.05, "treat_lfc": 0.585, "min_n": 3, "pareado": True,
                     "contrastes": {"tumor_frente_a_normal": ["tumor", "normal"]}},
        "entradas": [str(ruta_mat), str(ruta_sdrf)],
        "entradas_heredadas": {str(ruta_mat): sha256(ruta_mat)},
        "certificado": {"orden": ["entradas", "sellos", "corrida_unica", "diseno", "tumor_frente_a_normal", "tests"],
                        "tests": []},
    }
    ruta = tmp_path / "tmt_sintetico.yaml"
    caso["preregistro"] = str(ruta)
    ruta.write_text(yaml.safe_dump(caso, sort_keys=False), encoding="utf-8")
    monkeypatch.setattr(etapa, "exigir_arbol_limpio", lambda _sello: None)
    monkeypatch.delenv("ONCOGO_DATA_DIR", raising=False)
    trabajo = tmp_path / "ws"
    trabajo.mkdir()
    etapa.run(load_settings(RAIZ, data_workspace=trabajo, caso=str(ruta)))
    salida = trabajo / "results" / "casos" / "tmt_sintetico"
    certificado = json.loads((salida / "certificado.json").read_text(encoding="utf-8"))
    assert certificado["estado"] == "publicable", [(c["nombre"], c["estado"]) for c in certificado["casillas"]]
    tabla = pd.read_csv(salida / "contraste_tumor_frente_a_normal.tsv", sep="\t").set_index("protein_id")
    assert tabla["stat_method"].str.contains("paired").all()
    assert set(tabla.loc[[f"PROT{i:02d}" for i in range(5)], "clase"]) == {"diferente"}
    assert "diferente" not in set(tabla.drop(index=[f"PROT{i:02d}" for i in range(5)])["clase"])
