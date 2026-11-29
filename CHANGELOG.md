# Changelog

## 4.1.0 — sin publicar (rama `v4.1.0-portabilidad`)

Sin etiqueta. No cambia la corrida sellada `results/v3_7` ni sus 22 casillas:
`tests/test_caso_crc_equivalente.py` vuelve a derivar las casillas desde esa
carpeta y obtiene los mismos nombres, fuentes, criterios, estados y valores.

- Núcleo genérico en `src/oncogo_crc/nucleo/` (integridad, certificado,
  inferencia TREAT + TOST, SDRF, lectores MaxQuant y DIA-NN, mapeo a gen único).
  `oncogo_crc.v3.genes_tanaka` queda como alias de `nucleo.mapeo_gen_unico`.
- Lo propio del caso colorrectal pasa a `config/casos/crc.yaml`: prefijos
  `CP_`/`CN_`/`Normal_` (y su SDRF en `config/casos/sdrf/pxd055218.sdrf.tsv`),
  paneles de marcadores, nombre de la cohorte `Cohort1_proteinGroups.txt`,
  grupos y contrastes de `certified_inference`, huella del informe DIA-NN y
  orden de las 22 casillas (núcleo + bloque CRC).
- La etapa `v3_7` compara la huella SHA-256 de los tres insumos heredados
  (`results/certified/cptac_unshared_treat.tsv` y los dos resúmenes) con la del
  caso antes de calcular, y se detiene si no coinciden. Con
  `ONCOGO_PERMITIR_CONTRASTE_RECALCULADO=1` sigue, pero la casilla `entradas` falla.
- Etapa genérica `caso` (`oncogo-crc run --stage caso --caso <id>`) y demo de
  portabilidad `make demo-pxd011804`: colangiocarcinoma en suero, PRIDE
  PXD011804 (CC0). Guía en `docs/adaptacion.md`; informe en `docs/informe-v4.1.0.md`.
- `config/datasets.yaml` ya no nombra la etapa `ingest_cptac`, que no existe
  desde v4.0.0. El `Makefile` y `scripts/verificar_local.py` ya no apuntan por
  defecto al disco del autor (`/Volumes/JANCODATA`).
- `config/config.yaml`: el manifiesto sellado registra `cb615434…`, la versión
  de `f88eec3`. El commit `4c9b873` (20 de noviembre, después del sello) sólo
  cambió `paths` (quitó la ruta del disco del autor y añadió `data_dir`), por eso
  el árbol da `1c4b4c88…`. No se vuelve a sellar: la corrida sellada usó la versión anterior.

## 4.0.0 — 2026-11-20

El repositorio queda reducido al flujo que ejecuta la corrida v3.7, a su diseño,
a sus fuentes, a la bibliografía, a las pruebas y a la referencia sellada en
`results/v3_7`. No cambia esa corrida: la etiqueta `v3.7-final` sigue en
`595118ae` y el commit sellado sigue siendo `71b310a3`.

Salen del árbol de trabajo los materiales de redacción, las versiones v1 y v2
que la corrida no importa, las corridas `results/v3` y `results/v3_4` a
`results/v3_6`, la web generada y la caché de anotaciones. `results/v3_2` y
`results/v3_3` permanecen: son las carpetas de `v3.2-final` y `v3.3-final`,
y las pruebas de cronología las comparan con esas etiquetas. El historial y
la etiqueta `archivo/pre-v4.0.0` (`73e46b9`) conservan el árbol anterior.
No hubo repositorio privado: la integración de GitHub de este entorno no
puede crear repositorios.

## v3.7-final — etiqueta del 10 de noviembre de 2026

Corrida sellada el 11 de noviembre de 2026 (00:48–01:04 UTC) con Python 3.14.3.
Certificado `publicable`. Es la corrida que cita la tesis.

## v3.6-final a v3.2-final — 9 y 10 de noviembre de 2026

Corridas anteriores, cada una en su carpeta `results/v3_*` y en su etiqueta.
Siguen en el historial. Esta versión no las vuelve a ejecutar.
