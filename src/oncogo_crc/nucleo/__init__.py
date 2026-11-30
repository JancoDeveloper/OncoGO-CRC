"""Núcleo genérico del flujo: no depende de la enfermedad ni de las cohortes.

- ``mapeo_gen_unico``: grupo de proteínas de MaxQuant → símbolo de gen.
- ``sdrf``: metadatos de muestra tipo SDRF → diseño (muestra, columna, grupo).
- ``lectores``: proteinGroups.txt de MaxQuant (LFQ/intensidad) y matriz de DIA-NN.
- ``inferencia``: t moderada + TREAT + TOST + BH → diferente / equivalente / indeterminada.
- ``integridad``: SHA-256 de entradas declaradas y comparación con la huella esperada.
- ``certificado``: casillas genéricas y emisión del certificado.

Lo que depende del caso se lee de ``config/casos/<caso>.yaml`` (oncogo_crc.caso).
"""
