"""El caso PXD018830 (tejido de mama) carga el SDRF y el YAML sin tocar el núcleo."""

from __future__ import annotations

from pathlib import Path

from oncogo_crc.caso import cargar_caso
from oncogo_crc.nucleo.sdrf import columnas_por_grupo, diseno_desde_sdrf, leer_sdrf

RAIZ = Path(__file__).resolve().parents[1]


def test_pxd018830_diseno_wtl_21_contra_4() -> None:
    caso = cargar_caso(RAIZ, "pxd018830")
    assert caso.get("tipo") == "generico"
    assert caso.get("matriz.formato") == "maxquant_protein_groups"
    d = caso.get("diseno")
    diseno = diseno_desde_sdrf(
        leer_sdrf(RAIZ / str(d["sdrf"])),
        columna_grupo=str(d.get("columna_grupo")),
        columna_muestra=str(d.get("columna_muestra")),
        plantilla_columna=str(d.get("plantilla_columna", "{muestra}")),
        renombrar=d.get("renombrar") or {},
    )
    assert len(diseno) == 25
    grupos = columnas_por_grupo(diseno, diseno["columna"].tolist())
    assert sorted(grupos) == ["healthy", "tumor"]
    assert len(grupos["tumor"]) == 21
    assert len(grupos["healthy"]) == 4
    assert grupos["healthy"] == [
        "LFQ intensity NB01",
        "LFQ intensity NB02",
        "LFQ intensity NB03",
        "LFQ intensity NB04",
    ]
    assert "LFQ intensity LR082_WTL" in grupos["tumor"]
    assert "LFQ intensity LR266_WTL" in grupos["tumor"]
    # Las preparaciones FT no entran en este contraste.
    assert all("_FT" not in c for c in diseno["columna"])


def test_pxd018830_fuente_y_huella_declaradas() -> None:
    caso = cargar_caso(RAIZ, "pxd018830")
    fuentes = caso.get("fuentes")
    assert len(fuentes) == 1
    assert fuentes[0]["sha256"] == "234f64a1438d1bf695bd55cc6bb19b28cdb2a14ee69bd7ca6bcd706250f206e5"
    assert int(fuentes[0]["bytes"]) == 52723048
    assert fuentes[0]["licencia"] == "CC0"
    heredadas = caso.get("entradas_heredadas")
    assert heredadas["data/raw/pxd018830/proteinGroups.txt"] == fuentes[0]["sha256"]
