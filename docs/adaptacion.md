# Adaptar OncoGO-CRC a otro caso

Desde v4.1.0 el flujo tiene dos partes:

- **El núcleo** (`src/oncogo_crc/nucleo/`) y **la etapa genérica `caso`**
  (`src/oncogo_crc/stages/caso.py`). No saben de qué enfermedad se trata.
- **Un fichero por caso** en `config/casos/<id>.yaml`. Ahí está lo que depende
  de la enfermedad, del tejido, de las cohortes y de la plataforma.

El caso colorrectal es `config/casos/crc.yaml` y lo corre la etapa `v3_7`, la
de la tesis. Hay dos casos de portabilidad que corre la etapa `caso`:
`config/casos/pxd011804.yaml` (colangiocarcinoma en suero) y
`config/casos/pxd018830.yaml` (cáncer de mama en tejido). Los resultados de
los tres y la matriz de formatos están en [`docs/portabilidad.md`](portabilidad.md).

```bash
make demo-pxd011804                      # descarga, verifica el SHA-256 y corre
make demo-pxd018830                      # tejido de mama, 50 MB
# lo mismo, a mano:
python scripts/descargar_caso.py --caso pxd011804 --workspace workspace
oncogo-crc run --data-workspace workspace --caso pxd011804 --stage caso
```

La salida queda en `workspace/results/casos/<id>/`. El certificado es
`certificado.json`. Con el árbol de git sucio la etapa se detiene. Si se corre
con `ONCOGO_PERMITIR_ARBOL_SUCIO=1`, sigue, pero añade la casilla
`arbol_limpio` en `falla` y el certificado sale `no_publicable`.

## Qué tocar en cada escenario

| Quiero… | Fichero que se toca | Qué se escribe | ¿Hace falta código? |
|---|---|---|---|
| **Otra enfermedad** con una matriz ya cuantificada | `config/casos/<id>.yaml` nuevo, más su SDRF en `config/casos/sdrf/` | `fuentes` (URL + SHA-256), `matriz`, `diseno`, `analisis.contrastes`, `entradas`, `entradas_heredadas` y `certificado` | No: es lo que hace `pxd011804.yaml` |
| **Otro tejido o biofluido** (LCR, orina, otro órgano) | El mismo YAML: `tejido`, `paneles` y `diseno.columna_grupo` | Paneles de identidad tisular o de calidad preanalítica (en CRC, `paneles.mucosa`, `higado`…) | Sólo si se quiere una casilla que use el panel (hoy, en el bloque CRC) |
| **Plataforma LFQ de MaxQuant** (DDA) | `matriz.formato: maxquant_protein_groups` | `id_columna`, `plantilla_columna` (`LFQ intensity {muestra}` o `Intensity {muestra}`), `min_peptidos_unicos` | No |
| **Plataforma DIA** (DIA-NN) | `matriz.formato: diann_pg_matrix` | `id_columna: Protein.Group` y el nombre de la columna de cada corrida | No para `pg_matrix`. El informe largo de DIA-NN con filtros por q-valor sigue en el bloque CRC (`utils/dia_nn_plasma.py`) |
| **Plataforma TMT** (razones log2, p. ej. PDC) | `matriz.formato: matriz_log2_tsv`, `analisis.pareado: true`, `diseno.columna_participante` | Pares tumor/normal del mismo participante desde el SDRF | No (`tests/test_caso_pareado_tmt.py`). Para varios plexes con canal de referencia, normalizar antes o añadir un lector |
| **Otra base de anotación** (proteína → gen) | `anotacion.mapa_uniprot` en el YAML | Ruta a un TSV `uniprot` → `gene` (por defecto, UniProt revisada humana) | No. Otra especie: otro mapa |
| **Otra base para enriquecimiento** (Reactome, KEGG, MSigDB) | — | — | Sí: GO/GSEA sólo existe en el bloque CRC (`v3/cierre_v37.py`, pieza `go`). Hay que llevarla al núcleo |
| **Otros márgenes o alfa** | `analisis.alpha`, `analisis.treat_lfc`, `analisis.min_n` | Valores justificados para el problema (el YAML es el plan de análisis y se sella como preregistro) | No |
| **Cifras esperadas** (casilla `reproduce`) | `config/casos/<id>_esperado.tsv` | Una fila por métrica: `fichero`, `campo` (ruta JSON `a.b.c` o `columna=valor\|columna` en un TSV) y `tolerancia` | No. Se llena después de la primera corrida aceptada |
| **Otro motor** (FragPipe `combined_protein.tsv`, Spectronaut, AlphaPept) | `src/oncogo_crc/nucleo/lectores.py` y `_matriz()` en `stages/caso.py` | Un lector nuevo que devuelva la matriz log2 y su resumen | Sí: un adaptador de ~30 líneas |
| **Otro diseño** (más de dos grupos, covariables, lotes) | `analisis.contrastes` admite cualquier par de grupos | — | Covariables y lotes: sí; el núcleo sólo compara dos grupos (pareados o no) |

Pasos para un caso nuevo (la versión detallada, con PXD018830 como ejemplo,
está en [`docs/portabilidad.md`](portabilidad.md#4-cómo-agregar-un-conjunto-nuevo)):

1. Copiar `config/casos/pxd011804.yaml` a `config/casos/<id>.yaml` y cambiar el
   `id`, las `fuentes` (URL, SHA-256, licencia) y la `matriz`.
2. Poner el SDRF en `config/casos/sdrf/<id>.sdrf.tsv` (PRIDE publica uno para
   muchos proyectos). Revisar los grupos: en PXD011804 las 10 fibrosis
   periductales venían como `not available`; en PXD018830 el SDRF comunitario
   describía las corridas DIA y no las columnas LFQ, y el caso trae uno propio. Si una muestra queda sin grupo, la
   etapa se detiene; las reglas `diseno.asignar` quedan anotadas en
   `diseno.tsv` (`origen_grupo`).
3. Escribir los contrastes y los márgenes **antes** de mirar resultados. Hacer
   commit: el YAML se sella como preregistro.
4. `make descargar-caso caso CASO=<id>`. Con la primera corrida aceptada,
   llenar `config/casos/<id>_esperado.tsv`, hacer commit y volver a correr:
   `reproduce` tiene que pasar.

## Qué comprueba el certificado de un caso genérico

| Casilla | Nivel | Qué mira |
|---|---|---|
| `entradas` | núcleo | Están todas las entradas declaradas; no se leyó nada sin declarar; el SHA-256 de `entradas_heredadas` coincide (si no coincide, la etapa ni empieza) |
| `sellos` | núcleo | Cada fichero de salida tiene su `.sello.json` con el mismo commit, árbol limpio y preregistro |
| `corrida_unica` | núcleo | Todo viene de un solo proceso, que terminó con código 0 |
| `diseno` | caso | Cuántas muestras y cuántas por regla del caso |
| una por contraste | caso | El contraste se calculó y tiene proteínas evaluables; el valor son los conteos diferente / equivalente / indeterminada / conflicto |
| `cordura` | caso (opcional) | t de Welch + BH frente a la t moderada (Spearman), y qué ve cada una |
| `reproduce` | núcleo, parametrizada | Las cifras de `<id>_esperado.tsv`, dentro de su tolerancia |
| `tests` | núcleo | Las pruebas que declara el caso pasan |
| `arbol_limpio` | núcleo | Sólo aparece, en `falla`, si se forzó una corrida con el árbol sucio |

En el caso CRC, las 22 casillas son las mismas de v4.0.0, en el mismo orden.
Seis son del núcleo: `entradas`, `sellos`, `corrida_unica` y `tests` son
genéricas; `alcance` y `reproduce` son del núcleo y leen su configuración del
caso. Las 16 restantes forman el bloque CRC (`certificado.caso` en
`crc.yaml`).

## Componentes: genérico, parametrizable o específico

Clasificación hecha sobre el código de v4.1.0:

- **Genérico:** se usa sin cambios en otro caso.
- **Parametrizable:** se usa cambiando el YAML del caso.
- **Específico:** pertenece a la corrida CRC; para otro caso habría que reescribirlo.

| # | Componente | Dónde | Nivel | Nota |
|---|---|---|---|---|
| 1 | Orquestación y CLI | `cli.py`, `pipeline/registry.py`, `Makefile` | Genérico | `--caso` y la etapa `caso`; `v3_7` sigue siendo la corrida CRC |
| 2 | Sello de procedencia | `utils/sello.py` | Genérico | `hacer_sello(preregistro=…)`; el caso decide qué fichero se sella como preregistro |
| 3 | Vigilante de lecturas | `v3/vigilante.py` | Genérico | Registra cada `open()` bajo `results/`; en un caso, `version=casos/<id>` |
| 4 | Manifiesto e integridad SHA-256 | `nucleo/integridad.py` | Genérico | `escribir_manifiesto`, `comparar_huellas`, `exigir_huellas` |
| 5 | Lista de entradas e insumos heredados | `entradas`, `entradas_heredadas` del YAML | Parametrizable | En v4.0.0 estaba en `cierre_v37.ENTRADAS` |
| 6 | Certificado (emisión y casillas del núcleo) | `nucleo/certificado.py` | Genérico | `entradas`, `sellos`, `corrida_unica` y `tests` |
| 7 | Casillas `alcance` y `reproduce` | `nucleo/certificado.py` + `*_esperado.tsv` | Parametrizable | Valores esperados propios de cada caso |
| 8 | Bloque de 16 casillas CRC | `v3/cierre_v37.casillas_de_esta_corrida` | Específico | H1, H5–H10, suero, ML, multiverso, preanalítica, GO… |
| 9 | Preregistro y enmiendas | `config/preregistro_v3.yaml`, `v3/prereg.py`, `tests/test_cronologia.py` | Mecanismo genérico; contenido específico | En un caso genérico, el YAML del caso es el preregistro |
| 10 | Diseño desde SDRF | `nucleo/sdrf.py` | Genérico | `quitar`, `plantilla_columna`, `renombrar`, `asignar`, pares por participante |
| 11 | Grupos por prefijo (`CP_`, `CN_`, `Normal_`) | `caso.grupo_por_prefijo` + `crc.yaml` | Parametrizable | El mismo diseño está en `config/casos/sdrf/pxd055218.sdrf.tsv` |
| 12 | Lector MaxQuant `proteinGroups.txt` | `nucleo/lectores.leer_protein_groups` | Genérico | Quita Reverse, contaminantes y «sólo por sitio»; log2; 0 = ausente |
| 13 | Etiquetas de Tanaka (sufijos P/M/N) | `v3/etiquetas.py` + `crc.yaml` (`tejido_lfq`) | Parametrizable | Patrón y sufijos en el YAML |
| 14 | Lector DIA-NN `pg_matrix` | `nucleo/lectores.leer_pg_matrix_diann` | Genérico | — |
| 15 | Lector del informe largo DIA-NN y filtros q | `utils/dia_nn_plasma.py`, `v3/suero_v32.py` | Parametrizable | Huella y exigencia del informe sellado en `crc.yaml` (`exigir_informe_sellado`) |
| 16 | Matriz log2 / TMT pareado | `nucleo/lectores.leer_matriz_log2` + `analisis.pareado` | Genérico | El contraste CPTAC de la tesis lo calcula `certified_inference`; sus grupos están en `crc.yaml` |
| 17 | Mapeo a gen único | `nucleo/mapeo_gen_unico.py` (alias `v3/genes_tanaka.py`) | Genérico | Ocho módulos CRC lo llaman con la cohorte de `crc.yaml` |
| 18 | t moderada + TREAT + BH | `utils/moderated.py`, `nucleo/inferencia.py` | Genérico | Margen y alfa en el YAML |
| 19 | TOST, tres clases, alfa efectivo, efecto mínimo detectable | `nucleo/inferencia.py`, `v3/potencia.py` | Genérico | — |
| 20 | AUC con DeLong y nulo del máximo | `v3/auc.py` | Genérico | La regla de especificidad de H1 supone tres grupos (bloque CRC) |
| 21 | Faltantes (Fisher) y concordancia (signo, Lin, Deming) | `v3/faltantes.py`, `v3/concordancia.py` | Genérico | No están cableados en la etapa `caso`; se pueden llamar |
| 22 | Contaminantes por acceso | `v3/suero_v32.py` + biblioteca FASTA | Parametrizable | — |
| 23 | Paneles de marcadores (mucosa, hígado, H9, RAI) | `crc.yaml` (`paneles`) | Parametrizable | En v4.0.0 estaban en el código |
| 24 | Paneles de Geyer (eritrocitos, plaquetas, coagulación) | `config/preregistro_v3.yaml` | Parametrizable | Propios de suero/plasma |
| 25 | Modelos de control técnico (M1–M6) | `v3/ml_suero.py`, `stages/v3_3_ml.py` | Parametrizable | Clases y n por clase en `crc.yaml` (`suero_dia.ml`) |
| 26 | Multiverso (288 + 72 celdas) | `stages/v3_4.py`, `v3/rejilla_v34.py` | Específico | Las dimensiones están escritas en el código |
| 27 | Preanalítica y orden de adquisición | `stages/v3_5_preanalitica.py` | Parametrizable | Patrón de crudos y tamaños de PRIDE en `crc.yaml`; lector de fecha sólo para `.raw` de Thermo |
| 28 | H5–H10 (órgano, origen celular, ESM-2, carga tumoral, pQTL, HPA) | `v3/h5.py` … `v3/h10.py` | Específico | H8 lee `SH_`/`ST_` de PXD064655 en el código |
| 29 | Integración tejido → suero (7 pasos) | `v3/cierre_v37.py`, `v3/triangulacion.py` | Específico | Patrón reutilizable; criterios del caso |
| 30 | GO: ORA y GSEA | `v3/cierre_v37.py` (pieza `go`) | Específico | Para otra base de anotación hay que llevarlo al núcleo |
| 31 | Descarga | `scripts/descargar_datos.py` (CRC, Zenodo), `scripts/descargar_caso.py` (genérica) | CRC: específico; caso: genérico | `descargar_caso.py` verifica el SHA-256 de cada fuente |
| 32 | Proveedores PDC/PRIDE/iProX, contrastes por YAML de v1, metaanálisis v2 | — | No está en v4.x | Siguen en `v3.7-final` y `archivo/pre-v4.0.0` |

Recuento: 14 genéricos, 10 parametrizables, 5 específicos, 2 mixtos (#9 y #31) y 1
que no está en v4.x (#32).
