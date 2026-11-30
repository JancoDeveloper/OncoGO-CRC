# Informe v4.1.0: portabilidad (rama `v4.1.0-portabilidad`)

Fecha: 29 de noviembre de 2026. Rama creada desde `main` (`ec077c7`). **Sin
etiqueta v4.1.0.** No se movió, borró ni creó ninguna etiqueta; `v4.0.0` sigue
en `d38e005` y `v3.7-final` en `595118ae`. Tampoco se reescribió historia ni se
tocó `main`.

Este informe tiene cinco partes: cambios por frente, discrepancias, tabla de
componentes, demo con datos reales y guías para la tesis.

---

## 1. Cambios por frente

### Frente 1: que el código diga lo que dice la tesis

| Punto | Estado | Dónde |
|---|---|---|
| Descarga desde Zenodo | **Funciona** desde `main` (commit `8668695`, 20-nov) y, por tanto, desde la rama. Probada en limpio: `scripts/descargar_datos.py` → código 0. Bajó el informe DIA-NN (`A8A5AADD…`, 213 313 241 B), `Cohort1_proteinGroups.txt`, la matriz CPTAC, los tres insumos certificados, los embeddings ESM-2 y la biblioteca de contaminantes. En la etiqueta `v4.0.0`, `ZENODO` sigue en `…/deposit/PENDIENTE` | `scripts/descargar_datos.py` |
| SHA-256 del contraste TMT heredado | **Se verifica durante la corrida**, no sólo se registra. `v3_7` compara la huella de `results/certified/cptac_unshared_treat.tsv`, `inference_audit.json` y `certificado_resumen.json` con `crc.yaml` (`entradas_heredadas`) antes de calcular. Si no coinciden, se detiene (`HuellaDistinta`). Con `ONCOGO_PERMITIR_CONTRASTE_RECALCULADO=1` sigue, pero la casilla `entradas` queda en `falla` (`heredadas_distintas`) | `stages/v3_7.py`, `nucleo/integridad.py`, `tests/test_caso_crc_equivalente.py` |
| Fecha del CHANGELOG | 4.0.0 → **2026-11-20**, la fecha de la etiqueta (07:32 −05). Nueva sección 4.1.0 «sin publicar» | `CHANGELOG.md` |
| Etapa inexistente `ingest_cptac` | Quitada la línea de `config/datasets.yaml` | `config/datasets.yaml` |
| Huella de `config/config.yaml` | **Documentada, no resellada.** El manifiesto sellado registra `cb615434…`, que es `config.yaml` en `f88eec3` (1-oct), la versión que usó la corrida del 10–11-nov. El commit `4c9b873` (20-nov, después del sello) sólo cambió `paths` (quitó `/Volumes/JANCODATA/OncoGO-CRC` y añadió `data_dir`), y de ahí viene `1c4b4c88…`. Resellar falsearía la procedencia | `CHANGELOG.md` (4.1.0) |
| Rutas fijas al disco del autor | `Makefile`: `SALIDAS` pasa a `$(CURDIR)/salidas` y `TMPDIR` a `/tmp`. `scripts/verificar_local.py`: `TMPDIR` a `/tmp`. `README.md`: ejemplos con `/ruta/al/disco`. Los documentos históricos (`docs/reproducibilidad/*`, `reports/verificacion_local_2026-11-20.md`) se dejan como están: son registro | `Makefile`, `scripts/verificar_local.py`, `README.md` |
| Versión | `4.1.0.dev0` en `pyproject.toml` y `__init__.py` (sin etiqueta) | — |

### Frente 2: separar lo genérico de lo propio del caso

**Núcleo genérico** (`src/oncogo_crc/nucleo/`):

- `integridad`: SHA-256, manifiesto y comparación de huellas.
- `certificado`: emisión y casillas `entradas`, `sellos`, `corrida_unica`, `alcance`, `reproduce` y `tests`.
- `inferencia`: TREAT + TOST en tres clases, pareado y no pareado.
- `sdrf`: diseño desde SDRF y pares por participante.
- `lectores`: MaxQuant `proteinGroups`, DIA-NN `pg_matrix` y matriz log2/TMT.
- `mapeo_gen_unico`: antes `v3/genes_tanaka.py`, que queda como **alias retrocompatible**. El mapa UniProt es opcional y lo elige el caso.

**Caso CRC** (`config/casos/crc.yaml`). Todo lo que v4.0.0 tenía escrito en el código:

- prefijos `CP_`/`CN_`/`Normal_` → grupo, más el mismo diseño en formato SDRF (`config/casos/sdrf/pxd055218.sdrf.tsv`, 60 corridas: 20/20/20);
- los tres contrastes del suero;
- huella y tamaño del informe DIA-NN, y el **bloqueo estricto del informe sellado** (`exigir_informe_sellado: true`);
- cohorte `Cohort1_proteinGroups.txt` (URL, patrón `(CRC\d+)([PMN])\b` y sufijos P/M/N);
- grupos y contraste de `certified_inference` (`condition`, `tumor`/`normal`, `participant_id`, familias `unshared_log_ratio`/`log_ratio`, réplica `pride_crc_meta`);
- paneles (mucosa, hígado, mucosa baja, H9, objetivos RAI);
- lista de crudos de PXD055218 y sus tamaños en PRIDE;
- clases y n por clase de los modelos de control técnico;
- las 16 entradas de v4.0.0 más el propio `crc.yaml`;
- los insumos heredados con su SHA-256;
- el orden de las 22 casillas, con la separación núcleo (6) / bloque CRC (16).

**Certificado = casillas del núcleo + bloque del caso.** `casillas_de_esta_corrida` arma las 22 casillas con los constructores del núcleo y el bloque CRC. El orden, la fuente y el criterio son los de v4.0.0.

**Etapa genérica `caso`** (`oncogo-crc run --stage caso --caso <id>`). Hace lo siguiente:

1. Sella el YAML del caso como preregistro.
2. Compara huellas.
3. Activa el vigilante.
4. Arma el diseño desde el SDRF y lee la matriz.
5. Corre los contrastes TREAT + TOST y la cordura con Welch + BH.
6. Corre las pruebas que declara el caso.
7. Emite el certificado.

**Guía:** `docs/adaptacion.md` (qué fichero tocar por escenario y tabla de componentes).

**Pruebas nuevas:**

| Archivo | Qué comprueba |
|---|---|
| `tests/test_nucleo.py` | Núcleo (13 pruebas) |
| `tests/test_caso_crc_equivalente.py` | Constantes literales de v4.0.0 frente al caso; prefijos frente a SDRF en las 60 corridas; **las 22 casillas vueltas a derivar desde la carpeta sellada `results/v3_7`**; corte por huella heredada |
| `tests/test_demo_pxd011804.py` | Subconjunto real fijado por SHA-256 |
| `tests/test_caso_pareado_tmt.py` | Diseño pareado tipo TMT, sólo con configuración |

### Frente 3: demo con datos reales de otra enfermedad

Ver la sección 4.

---

## 2. Discrepancias tesis ↔ código

**Resueltas en el código (rama):**

| # | Antes | Ahora |
|---|---|---|
| D2 | El SHA-256 del contraste TMT heredado se registraba, pero no se comparaba durante la corrida | Se compara antes de calcular; si es distinto, la corrida se detiene o la casilla `entradas` falla |
| D3 | `v4.0.0` no descargaba de Zenodo | Funciona desde `main` y en la rama; probado en limpio |
| D4 | CHANGELOG 19-nov frente a etiqueta 20-nov | CHANGELOG: 20-nov |
| D6 | `config.yaml` ≠ huella sellada | Explicado en el CHANGELOG (cambio sólo de `paths` posterior al sello) |
| D7 (parte de código) | Rutas por defecto al disco del autor en `Makefile` y `verificar_local.py` | Por defecto relativas o `/tmp` |
| D9 | `datasets.yaml` nombraba `ingest_cptac` | Quitado |
| Fila 3 de la tabla | Certificado sin separar | 6 casillas del núcleo + 16 del bloque CRC, declaradas en `crc.yaml` |
| Fila 6 | DIA-NN sellado por código | Bloqueo configurable por caso (`exigir_informe_sellado`); en CRC sigue en `true` |
| Fila 18 / D5 | `gen_unico` «de Tanaka» | Módulo genérico `nucleo/mapeo_gen_unico`; la cohorte la elige el caso |

**Las debe corregir la tesis (no el código):**

- **D1 (3.11.2):** el determinismo M2 y la regresión v1 **no son casillas** del certificado. Separar «22 casillas» de «otras comprobaciones» y poner las 22 en un anexo (nombres y orden: `crc.yaml`, `certificado.orden`).
- **D2 (3.3.1):** redactar como «registra su SHA-256 y, desde v4.1.0, lo compara con el manifiesto antes de calcular».
- **D3 (3.1.6, paso 3):** citar `main` ≥ `8668695` o la futura v4.1.0, no `v4.0.0`, para la descarga desde Zenodo.
- **D4 (3.1.5):** v4.0.0 = 20-nov-2026.
- **D5 (anexo A):** `gen_unico` lo llaman 8 módulos; desde v4.1.0 es `nucleo/mapeo_gen_unico`.
- **D6:** «la igualdad byte a byte vale para los datos, no para `config.yaml`, cuyo cambio posterior es sólo de rutas».
- **D7:** la regresión v1 completa exige insumos que no están en Zenodo (manifiestos v1/v2 del disco del autor). Ver la sección 5.
- **D8 / fila 24:** son 7 pasos, no 5.
- **Fila 25:** los proveedores PDC/PRIDE/iProX no están en v4.x.

---

## 3. Tabla final de componentes

Hecha sobre el código de v4.1.0. Es la misma que `docs/adaptacion.md` y está pensada para 3.1.7.

| # | Componente | Dónde | Nivel |
|---|---|---|---|
| 1 | Orquestación y CLI | `cli.py`, `pipeline/registry.py`, `Makefile` | Genérico |
| 2 | Sello de procedencia | `utils/sello.py` | Genérico |
| 3 | Vigilante de lecturas | `v3/vigilante.py` | Genérico |
| 4 | Manifiesto e integridad SHA-256 | `nucleo/integridad.py` | Genérico |
| 5 | Entradas e insumos heredados | YAML del caso | Parametrizable |
| 6 | Certificado + 4 casillas genéricas | `nucleo/certificado.py` | Genérico |
| 7 | Casillas `alcance` y `reproduce` | núcleo + `*_esperado.tsv` | Parametrizable |
| 8 | Bloque de 16 casillas CRC | `v3/cierre_v37.py` | Específico |
| 9 | Preregistro y enmiendas | `config/preregistro_v3.yaml`, `v3/prereg.py` | Mecanismo genérico; contenido específico |
| 10 | Diseño desde SDRF | `nucleo/sdrf.py` | Genérico |
| 11 | Grupos por prefijo | `caso.py` + `crc.yaml` | Parametrizable |
| 12 | Lector MaxQuant | `nucleo/lectores.py` | Genérico |
| 13 | Etiquetas P/M/N de Tanaka | `v3/etiquetas.py` + `crc.yaml` | Parametrizable |
| 14 | Lector DIA-NN `pg_matrix` | `nucleo/lectores.py` | Genérico |
| 15 | Informe largo DIA-NN + filtros q | `utils/dia_nn_plasma.py`, `v3/suero_v32.py` | Parametrizable |
| 16 | Matriz log2 / TMT pareado | `nucleo/lectores.py`, `analisis.pareado` | Genérico |
| 17 | Mapeo a gen único | `nucleo/mapeo_gen_unico.py` | Genérico |
| 18 | t moderada + TREAT + BH | `utils/moderated.py`, `nucleo/inferencia.py` | Genérico |
| 19 | TOST, tres clases, alfa efectivo, efecto mínimo | `nucleo/inferencia.py`, `v3/potencia.py` | Genérico |
| 20 | AUC (DeLong, nulo del máximo) | `v3/auc.py` | Genérico |
| 21 | Faltantes y concordancia | `v3/faltantes.py`, `v3/concordancia.py` | Genérico |
| 22 | Contaminantes por acceso | `v3/suero_v32.py` + FASTA | Parametrizable |
| 23 | Paneles de marcadores | `crc.yaml` | Parametrizable |
| 24 | Paneles de Geyer | `preregistro_v3.yaml` | Parametrizable |
| 25 | Modelos de control técnico M1–M6 | `v3/ml_suero.py` + `crc.yaml` | Parametrizable |
| 26 | Multiverso | `stages/v3_4.py`, `v3/rejilla_v34.py` | Específico |
| 27 | Preanalítica (orden de adquisición) | `stages/v3_5_preanalitica.py` + `crc.yaml` | Parametrizable |
| 28 | H5–H10 | `v3/h5.py` … `v3/h10.py` | Específico |
| 29 | Integración tejido → suero (7 pasos) | `v3/cierre_v37.py`, `v3/triangulacion.py` | Específico |
| 30 | GO: ORA y GSEA | `v3/cierre_v37.py` | Específico |
| 31 | Descarga | `descargar_datos.py` (CRC) / `descargar_caso.py` | Específico / genérico |
| 32 | Proveedores y contrastes v1, metaanálisis v2 | — | No están en v4.x (en `v3.7-final`) |

Recuento: 14 genéricos, 10 parametrizables, 5 específicos, 2 mixtos (#9 y #31) y 1 que no está en v4.x (#32).

---

## 4. Dataset de la demo y resultados

### Elección: PRIDE **PXD011804**, colangiocarcinoma en suero

| Campo | Valor |
|---|---|
| ID | PXD011804 (PRIDE) |
| URL del fichero | https://ftp.pride.ebi.ac.uk/pride/data/archive/2019/08/PXD011804/proteinGroups.txt |
| SDRF | `PXD011804_community_annotated.sdrf.tsv` del mismo directorio (copia en `config/casos/sdrf/`, SHA-256 `f1de867d…`) |
| Licencia | CC0 |
| Tamaño | `proteinGroups.txt`: 3 325 792 B (3,3 MB) |
| Huellas | SHA-256 `beb740f36fb177647d23bf2bd7e26df21b23b0f3bdc14b9c5cc88686cca9bf26`; SHA-1 publicada por PRIDE `df3962f82b2bcd61abc4f8a6a54f2c15791f63d2`; ambas verificadas en la descarga |
| Artículo | Duangkumpha K. *et al.* «Discovery and Qualification of Serum Protein Biomarker Candidates for Cholangiocarcinoma Diagnosis». *J Proteome Res* 2019;18(9):3305–3316. DOI **10.1021/acs.jproteome.9b00242** (verificado en Crossref), PMID 31310545 |
| Diseño | 30 sueros depletados: 10 colangiocarcinoma (CCA), 10 fibrosis periductal (PDF) y 10 sanos. TripleTOF 5600, DDA, MaxQuant 1.6.0.16 con LFQ |

**Por qué este:**

- Es otra enfermedad y el mismo tipo de pregunta que la tesis: biomarcadores en suero, enfermedad frente a control de enfermedad frente a sanos. Es el análogo directo de CRC / colonoscopia negativa / sanos.
- Es pequeño (3,3 MB) y real.
- Está en un formato que el flujo ya lee (MaxQuant `proteinGroups.txt` con LFQ) y trae SDRF.
- Su licencia es abierta.
- El artículo da una referencia externa: S100A9, TRX (TXN) y CDHR2 como candidatos validados.

**Descartados:**

- PXD027294 (tuberculosis, saliva): los grupos no están etiquetados.
- PXD032912 (artritis reumatoide): los datos vienen en zip grande.
- PXD030883: evaluado y descartado frente a PXD011804.

**Hallazgo del SDRF:** el SDRF comunitario anota las 10 muestras `Serum_PDF*` como `disease = not available`. El caso las asigna a `periductal_fibrosis` con una regla explícita (`diseno.asignar`), y `diseno.tsv` marca el origen (`origen_grupo = regla_del_caso`, 10 muestras). Sin esa regla, la etapa se detiene.

**Hallazgo de la matriz:** este `proteinGroups.txt` no trae `Gene names` ni `Fasta headers`: la cabecera FASTA viene pegada al identificador. Sin un mapa, ningún grupo tendría gen. El caso declara la base de anotación (`anotacion.mapa_uniprot`, UniProt revisada humana): **262 de 300** grupos tienen gen único.

### Qué corrió y cómo

| Componente | Resultado |
|---|---|
| Descarga, SHA-256, manifiesto, sello, vigilante y certificado | **Tal cual** (núcleo) |
| Diseño desde SDRF, lector MaxQuant, TREAT + TOST y mapeo a gen | **Sólo configuración** (`config/casos/pxd011804.yaml`) |
| Casillas del bloque CRC: H1–H10, multiverso, preanalítica, GO, integración tejido → suero, paneles de Geyer, controles de mucosa | **No aplican** (específicos del CRC o sin datos equivalentes) |
| ML de control técnico | **No aplica**: no se cableó en la etapa genérica |

**Cambios de código que pidió la demo** (hechos en el núcleo, no en el caso):

1. Mapa UniProt opcional en `mapeo_gen_unico`.
2. Regla `asignar` en el diseño SDRF, por el `not available`.
3. `ONCOGO_PERMITIR_ARBOL_SUCIO` para desarrollo, que deja la casilla `arbol_limpio` en `falla`.

### Resultados

`make demo-pxd011804` en un espacio vacío tardó **8 s**, con la descarga incluida. Commit `16f4921`, árbol limpio. Certificado **`publicable`**: 10/10 casillas en `pasa`.

| Contraste | n | Evaluables | Diferente | Equivalente | Indeterminada | Conflicto |
|---|---|---|---|---|---|---|
| CCA frente a sanos | 300 | 190 | 0 | 50 | 250 | 0 |
| CCA frente a fibrosis | 300 | 191 | 0 | 42 | 258 | 0 |
| Fibrosis frente a sanos | 300 | 194 | 0 | 94 | 206 | 0 |

Filtros de la matriz: 349 grupos leídos → 300. Salieron 6 Reverse, 30 contaminantes y 13 «sólo por sitio». Quedan 5447 de 9000 celdas observadas (60,5 %).

**Cordura con una prueba estándar** (t de Welch + BH, |log2FC| ≥ 0,585 como filtro posterior):

- El log2FC es idéntico (diferencia máxima 0).
- La t moderada y la de Welch ordenan casi igual: Spearman 0,998, 0,999 y 0,998.
- Welch + BH + umbral marca 7, 4 y 0 proteínas que TREAT no marca. En CCA frente a sanos: ANPEP (+2,17; padj TREAT 0,39), CFH, ITIH3, RBP4, CLEC3B, COMP y PGLYRP2.
- Lectura: TREAT prueba |log2FC| > umbral como hipótesis, en lugar de filtrar después, y con 10 frente a 10 es más conservadora. Es la misma conducta que en el CRC.
- **S100A9**, el candidato principal del artículo: log2FC **+2,38** (CCA > sanos), en la misma dirección que el artículo, pero `indeterminada` (padj 0,89).
- TXN y CDHR2 tienen grupo y gen, pero no llegan a ser evaluables (pocas observaciones).

Conclusión prudente: la demo prueba **portabilidad e integridad**, no replica el hallazgo del artículo. El artículo validó con ELISA en más muestras; con n = 10 por grupo y un margen de log2(1,5), el flujo no declara diferencias.

**Prueba automatizada:** `tests/test_demo_pxd011804.py` usa un subconjunto real versionado (`tests/datos/pxd011804/proteinGroups_subconjunto.txt`, 46 grupos y 30 muestras, 13 kB, SHA-256 `17e159fa…` fijado en la prueba). Corre la etapa, exige certificado `publicable` y comprueba:

- los grupos 10/10/10;
- los filtros;
- S100A9 → gen y signo;
- que una huella distinta detiene la corrida.

Las cifras de la demo completa están en `config/casos/pxd011804_esperado.tsv` (25 métricas), que revisa la casilla `reproduce`.

---

## 5. Equivalencia del caso CRC

Tres capas de evidencia. Se usan los mismos datos (`ws-crc`, bajados de Zenodo y PRIDE) y la misma caja Linux (Python 3.14.10, un hilo, `PYTHONHASHSEED=0`).

**1. Las 22 casillas, vueltas a derivar desde la corrida sellada** (`tests/test_caso_crc_equivalente.py::test_las_casillas_se_rederivan_de_la_corrida_sellada`):

- `casillas_de_esta_corrida` de v4.1.0 corre sobre una copia de `results/v3_7`.
- El resultado son los mismos 22 nombres, en el mismo orden (igual a `crc.yaml`, `certificado.orden`).
- Para las 22 coinciden también la fuente y el criterio, y para 21 el estado y el valor, byte a byte en JSON. La excepción es `corrida_unica`, que lleva el pid del proceso.
- Es la prueba sobre las casillas que la corrida produce de verdad, no sobre casillas inventadas.

**2. Constantes del caso = literales de v4.0.0** (mismo archivo): pruebas que fallan si `crc.yaml` cambia un valor. Cubren:

- huella y tamaño del informe DIA-NN;
- paneles mucosa, hígado, mucosa baja, H9 y RAI;
- pares del suero;
- sufijos y patrón de Tanaka;
- las 16 entradas;
- grupos y familias del contraste TMT;
- patrón y tamaños de los crudos;
- clases y n del ML.

Además, las 60 corridas del suero dan el mismo grupo por prefijo y por SDRF (20/20/20). `build_plasma_metadata` da la misma tabla que v4.0.0.

**3. Corrida completa `v3_7`: `main` (`ec077c7`) frente a la rama (`16f4921`)**, misma caja, mismos datos:

- Las dos llegan hasta `h7` y se detienen igual en `h8`: `FileNotFoundError: h6_origen_celular.tsv`. Faltan la referencia unicelular del HPA y Pelka (`external/referencia_unicelular`), que no están en Zenodo, así que H6 queda `no_evaluable` y H8 lo da por supuesto. **El defecto también está en `main`** (no lo introduce la rama) y queda anotado como pendiente.
- Resultado en las 83 salidas comunes:
  - **54 ficheros idénticos byte a byte** y **21 JSON idénticos** salvo el bloque `sello` (commit y fecha).
  - `multiverso*.json` sólo difiere en `r1_sha256`, que es la huella de `k1_sensibilidad_normalizacion.json`, un fichero que lleva el sello con el commit.
  - `manifest_entradas.sha256` difiere porque la rama declara `config/casos/crc.yaml` como entrada 17.
  - `h5` y las tablas de `h7` difieren sólo porque en la corrida de `main` falló la descarga de HGNC (curl, tiempo agotado, código 28). En la de la rama sí bajó, y su `h5` coincide numéricamente con el sellado.
  - **Ninguna cifra cambia por el código.**
- Frente a la carpeta sellada (`results/v3_7`, macOS/M4, Python 3.14.3): 68 ficheros iguales (18 byte a byte, 13 salvo sello y 37 numéricamente a 1e-9). Las diferencias tienen todas una causa que no es el código:
  - insumos externos que faltan en esta caja: Pelka/HPA (H6 y H7), la fuente de K2 y los ortólogos UniProt del *entrapment*;
  - permisos del fichero (`0o700` frente a `0o644`);
  - la corrida incompleta (`changelog_numeros`, `corrida.json`);
  - las probabilidades fuera de pliegue del ML (diferencia máxima 0,013 entre plataformas; los resúmenes `ml_*.json` coinciden).
- Una corrida de la cabeza final de la rama queda en curso; su resultado va en la sección 8.

**Qué no se pudo volver a correr aquí:**

- H6, H8, H9, H10 y el cierre (GO, priorización y certificado completo), por falta de la referencia unicelular y el atlas del HPA, que no están en el depósito;
- la preanalítica con los 60 crudos `.raw` (unos 65 GB);
- `test_manifiesto_v1_existe_y_coincide`, porque los manifiestos v1/v2 del disco del autor no están en Zenodo. Falla igual en `main`.

**Verificación del SHA-256 del contraste TMT en ejecución:** se comprobó con datos reales y con una prueba.

- **Datos reales:** con los ficheros de Zenodo, `v3_7` pasa el control y calcula.
- **Prueba** `test_v3_7_compara_la_huella_del_contraste_antes_de_calcular`: con un `cptac_unshared_treat.tsv` distinto, la etapa se detiene con `HuellaDistinta`.
- **Por qué no basta un recálculo:** un `make certified` en Linux da los mismos conteos que el sellado (688 / 307…), pero no los mismos bytes (diferencia relativa ~4e-14). Por eso la corrida exige el fichero sellado.

---

## 6. Pruebas

| Suite | Resultado |
|---|---|
| `pytest` completo sin espacio de datos (como en CI) | **179 passed, 10 skipped**, 0 fallos (`main`: 153 passed, 10 skipped) |
| `pytest` completo con el espacio de datos de Zenodo (`ONCOGO_CRC_DATA_WORKSPACE=ws-crc`) | 181 passed, 7 skipped, **1 failed**: `test_regresion_v1.py::test_manifiesto_v1_existe_y_coincide`. Falla igual en `main`: los manifiestos v1/v2 no están en Zenodo |
| `ONCOGO_REGRESION_V1=1` (regresión v1 completa) | La reejecución reproduce los 7 números de v1; sólo falla el mismo test de manifiesto |
| `ruff check src tests scripts` | Sin errores |
| `make demo-pxd011804` (espacio vacío, árbol limpio) | Certificado `publicable`, 10/10 casillas, 8 s |

Pruebas nuevas: `test_nucleo.py` (13), `test_caso_crc_equivalente.py` (8), `test_demo_pxd011804.py` (3) y `test_caso_pareado_tmt.py` (2).

---

## 7. Guías para la tesis (viñetas, no prosa final)

### 3.1.7 Componentes genéricos y específicos del caso de estudio

- Criterio en tres niveles, con la definición operativa de v4.1.0:
  - **genérico**: el núcleo lo usa sin cambios;
  - **parametrizable**: se cambia en `config/casos/<id>.yaml`;
  - **específico**: pertenece al bloque CRC.
- Insertar la tabla de la sección 3 de este informe (32 filas; recuento 14 / 10 / 5 / 2 mixtos / 1 fuera de v4.x). El director pidió la tabla en 3.1, así que va aquí y no en un anexo.
- Recolorear la Fig. 4 por nivel. Basta con tres colores; no hace falta una figura nueva.
- Certificado: 22 casillas = 6 del núcleo (`entradas`, `sellos`, `corrida_unica`, `tests` genéricas; `alcance` y `reproduce` parametrizadas) + 16 del bloque CRC. Las 22 van en un anexo con fuente y criterio (D1).
- Declarar que v4.0.0 estaba sellada al caso: prefijos, huella del informe DIA-NN y paneles en el código. v4.1.0 los lleva a `crc.yaml` sin cambiar ninguna casilla: se demuestra re-derivando las 22 casillas desde la carpeta sellada.
- Lo que sigue siendo específico y por qué: H5–H10, multiverso, GO e integración tejido → suero. Son las hipótesis del caso, no infraestructura.

### 3.1.8 Guía de adaptación a otros datos y enfermedades

- Remitir a `docs/adaptacion.md` y resumir su tabla «quiero… / fichero / ¿código?».
- Por plataforma:
  - **LFQ** (MaxQuant): sólo configuración, demostrado con PXD011804.
  - **DIA** (DIA-NN `pg_matrix`): sólo configuración. El informe largo con filtros q sigue en el bloque CRC.
  - **TMT**: matriz log2 + `analisis.pareado`; probado con datos sintéticos. Varios plexes exigen normalizar antes.
- Por matriz biológica: tejido o biofluido nuevo = paneles nuevos en el YAML (identidad tisular, calidad preanalítica). La regla de lectura de controles se reutiliza.
- Base de anotación: `anotacion.mapa_uniprot`. GO/GSEA aún no está en el núcleo; declararlo como trabajo futuro.
- Otro motor (FragPipe, Spectronaut): un lector nuevo en `nucleo/lectores.py`, de unas 30 líneas.
- Procedimiento en 4 pasos:
  1. YAML + SDRF;
  2. contrastes y márgenes antes de mirar, con commit (se sella como preregistro);
  3. primera corrida;
  4. llenar las cifras esperadas y volver a correr hasta que `reproduce` pase.
- La demo es un plus, no el centro: un párrafo con PXD011804, el certificado `publicable` en 8 s y la tabla de conteos.

### Discusión: contribución bioinformática

- **Posición frente al estado del arte:** basta una **matriz de comparación con citas** (ya hay borrador en el plan de ajustes, sección 2.8). Ejes:
  - plataformas;
  - integración entre cohortes;
  - inferencia (diferencia / equivalencia / indeterminada);
  - robustez (multiverso);
  - verificación (preregistro, sellos, cifras esperadas, certificado).
- **Aporte 1, inferencia en tres clases** (TREAT + TOST + alfa efectivo + efecto mínimo detectable): «no hay señal» se separa de «no se pudo medir». La demo lo reproduce en otra enfermedad: 0 diferentes, 50 equivalentes y 250 indeterminadas.
- **Aporte 2, verificación y no sólo reejecución:**
  - sello por fichero;
  - vigilante de lecturas;
  - huellas de insumos heredados comparadas durante la corrida (nuevo en v4.1.0);
  - cifras esperadas;
  - certificado.
  Se contrasta con los gestores de flujos, que repiten la ejecución pero no verifican el resultado.
- **Aporte 3, portabilidad demostrada:** núcleo + caso en YAML; un segundo caso real corre sin tocar código. Límites honestos:
  - el núcleo genérico cubre contrastes de dos grupos;
  - covariables, lotes, GO y multiverso siguen en el bloque CRC.
- **Modelos de control técnico** (el ML exploratorio):
  - presentarlos así, como aporte metodológico: sirven para refutar una separación aparente (M3 frente a M5), no para vender un clasificador;
  - **declarar que entraron por enmienda** después de ver datos, con n = 40 y sin validación externa;
  - en v4.1.0 sus clases son configurables (`suero_dia.ml`).
- **Límites:**
  - sin contenedor en la ejecución de referencia;
  - los bytes de un recálculo cambian entre plataformas en ~1e-14 relativo (macOS/M4 frente a Linux): mismos conteos, distinta huella;
  - por eso la corrida exige el fichero sellado de Zenodo y no un recálculo local.

---

## 8. Pendientes

- **Push y PR:** ver el estado al final de este informe.
- **`h8` sin `h6_origen_celular.tsv`:** cuando H6 queda `no_evaluable`, H8 se cae en vez de quedar `no_evaluable`. Está en `main` y en la rama; conviene corregirlo en otra rama, porque toca una pieza sellada.
- **Insumos externos fuera de Zenodo:** la referencia unicelular (Pelka, HPA), el atlas del HPA para H10, los ortólogos UniProt y los manifiestos v1/v2. Para que un tercero repita la corrida completa, hay que depositarlos o documentar su descarga.
- **Etiqueta v4.1.0:** no se creó. Le corresponde al autor después de revisar y fusionar.
- **Núcleo genérico:** GO/GSEA, el multiverso, covariables y lotes siguen en el bloque CRC (trabajo futuro, declarado en la guía).
- **Tesis:** aplicar D1–D8 (sección 2) y las guías de la sección 7.

**Corrida de la cabeza final de la rama:** `5a9b9fe` (domingo 29-nov-2026, hora de Bogotá, UTC−5). `pytest` completo sin espacio de datos: **179 passed, 10 skipped, 0 failed** (2 deseleccionadas por marcador e2e). Las omisiones son esperadas: 4 por falta de `torch` (ESM-2), 4 de regresión v1 sin el espacio v1 montado, 1 por la librería de Frankenfield y 1 por el informe DIA-NN, que no está en el disco. `ruff check src tests scripts`: sin errores. `make demo-pxd011804` en un espacio vacío (`/tmp/ws-demo`): certificado **`publicable`**, 10/10 casillas en `pasa`, 9 s. No hizo falta ningún arreglo. El único commit posterior es este cierre del informe, que solo toca documentación.

**Push y PR:** no se hizo push. La caja no tiene credenciales de GitHub para `git push` y el conector de GitHub no puede subir commits, solo abrir un PR desde una rama que ya esté en GitHub. La rama queda lista en local y empaquetada en `oncogo-v4.1.0-portabilidad.bundle` (`main..v4.1.0-portabilidad`). Para publicarla: `git fetch <bundle> v4.1.0-portabilidad:v4.1.0-portabilidad && git push origin v4.1.0-portabilidad`, y luego abrir el PR contra `main`.
