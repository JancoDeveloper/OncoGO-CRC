"""Sin crudos ni external/ del disco, v3_7 se detiene al empezar y dice qué falta."""

from __future__ import annotations

import pytest


def test_sin_disco_la_etapa_nombra_lo_que_falta(tmp_path, monkeypatch):
    from oncogo_crc.settings import load_settings
    from oncogo_crc.stages import v3_7

    monkeypatch.delenv("ONCOGO_DATA_DIR", raising=False)
    monkeypatch.delenv("ONCOGO_V37_PARCIAL", raising=False)
    settings = load_settings(data_workspace=tmp_path)
    faltan = v3_7._faltan_insumos(settings)
    assert any("0 de 60 crudos" in f for f in faltan)
    assert "external/pxd055218_metadata" in faltan
    with pytest.raises(v3_7.FaltanInsumos, match="ONCOGO_V37_PARCIAL=1"):
        v3_7._exigir_insumos_completos(settings)


def test_modo_parcial_no_exige(tmp_path, monkeypatch):
    from oncogo_crc.settings import load_settings
    from oncogo_crc.stages import v3_7

    monkeypatch.delenv("ONCOGO_DATA_DIR", raising=False)
    monkeypatch.setenv("ONCOGO_V37_PARCIAL", "1")
    v3_7._exigir_insumos_completos(load_settings(data_workspace=tmp_path))
