"""Alias retrocompatible de v4.0.0.

El mapa de grupo de proteínas a gen es genérico y vive en
:mod:`oncogo_crc.nucleo.mapeo_gen_unico`. La ruta de la cohorte de Tanaka
(PXD034575) la da ``config/casos/crc.yaml`` (cohortes.tejido_lfq.protein_groups).
"""

from oncogo_crc.nucleo.mapeo_gen_unico import (  # noqa: F401
    _GN,
    _ISOFORMA,
    base,
    filas_de_gen,
    gen_unico,
    genes_de,
    mapa_genes,
)
