# Changelog

## 4.1.0 — en `main`, sin etiqueta

Sin etiqueta. No cambia la corrida sellada `results/v3_7` ni sus 22 casillas:
`tests/test_caso_crc_equivalente.py` vuelve a derivar las casillas desde esa
carpeta y obtiene los mismos nombres, fuentes, criterios, estados y valores.

- Tercer caso de portabilidad, PXD018830 (tejido de cáncer de mama, LFQ de
  MaxQuant): `config/casos/pxd018830.yaml`, SDRF propio y `make
  demo-pxd018830` (PR #8). Certificado `publicable`, 8 de 8 casillas.
- `docs/portabilidad.md`: los tres casos con cifras y fuentes, los cinco ejes
  de la revisión del director, cómo agregar un conjunto nuevo y la matriz de
  formatos soportados y pendientes. Sección nueva en el `README.md` y página
  `portabilidad.html` en el sitio.
- `scripts/comparar_con_referencia.py` ignora los ficheros AppleDouble `._*`
  que macOS escribe en discos ExFAT (`tests/test_comparar_con_referencia.py`).
  En la corrida completa del 30-nov-2026 eran 242 de los 282 ficheros
  señalados por `make verificar`.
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
- Verificación en el Mac sin el disco de datos (29 y 30 de noviembre de 2026):
  - `v3_7` se detiene al empezar (`FaltanInsumos`) si faltan los 60 crudos de
    PXD055218, `external/pxd055218_metadata`, la referencia unicelular del HPA o
    `blood_pea_disease_de.tsv.zip`, y nombra lo que falta. Antes corría unos
    16 minutos y caía en explicación con `KeyError: 'crudo'`.
    `ONCOGO_V37_PARCIAL=1` corre las piezas posibles sin certificado.
  - H8 queda `no_evaluable` si H6 no escribió `h6_origen_celular.tsv`.
  - `verificar-datos` informa `config.yaml` como diferencia documentada (solo la
    huella exacta `1c4b4c88…`).
  - `test_manifiesto_v1_existe_y_coincide` se omite con motivo si los manifiestos
    v1/v2 no están en el workspace (viven en el disco de datos).
  - El test e2e ya no choca con la comparación de huellas heredadas.
  - `scripts/download/pxd055218_crudos.py` reanuda descargas parciales.
  - `scripts/corrida_nocturna.sh` (corrida completa en un disco externo, reanudable)
    y `scripts/resumen_evidencias.py` (arma `RESUMEN-EVIDENCIAS.md`).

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
