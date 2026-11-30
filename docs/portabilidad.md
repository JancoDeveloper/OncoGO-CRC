# Portabilidad y reproducibilidad: tres conjuntos públicos

Estado de `main` el 30 de noviembre de 2026 (versión 4.1.0 sin etiqueta).
Cada cifra de esta página sale de un fichero de salida o de un log de las
corridas de ese día; la fuente está al lado. Lo que no se ha probado está
marcado como tal al final.

La página sigue el enfoque de la revisión del director: qué limitaciones de
los flujos existentes aborda OncoGO-CRC en cinco ejes, qué parte del código es
reutilizable y qué parte es propia del caso, cómo se adapta a un conjunto
nuevo, y cuál es el aporte bioinformático.

## 1. Los tres casos comprobados

| | PXD055218 | PXD011804 | PXD018830 |
|---|---|---|---|
| Enfermedad | Cáncer colorrectal (caso de la tesis) | Colangiocarcinoma | Cáncer de mama |
| Matriz biológica | Suero | Suero depletado | Tejido |
| Plataforma y formato de entrada | DIA, informe de DIA-NN (bloque CRC, etapa `v3_7`) | DDA, LFQ de MaxQuant (`proteinGroups.txt`) | DDA, LFQ de MaxQuant 1.6.0.16 (`proteinGroups.txt`) |
| Diseño | 20 CP, 20 CN, 20 sanos; 60 crudos | 10 colangiocarcinoma, 10 fibrosis periductal, 10 sanos | 21 tumores y 4 tejidos normales (lisado total, WTL) |
| Artículo | Rai et al. 2025, [10.1021/acs.jproteome.5c00285](https://doi.org/10.1021/acs.jproteome.5c00285) | Duangkumpha et al. 2019, [10.1021/acs.jproteome.9b00242](https://doi.org/10.1021/acs.jproteome.9b00242) | De Marchi et al. 2021, [10.1021/acs.jproteome.1c00243](https://doi.org/10.1021/acs.jproteome.1c00243) |
| PRIDE | [PXD055218](https://www.ebi.ac.uk/pride/archive/projects/PXD055218) | [PXD011804](https://www.ebi.ac.uk/pride/archive/projects/PXD011804) | [PXD018830](https://www.ebi.ac.uk/pride/archive/projects/PXD018830) |
| Licencia de los datos | Ver `docs/fuentes_de_datos.md` | CC0 | CC0, atribuida por la política de PRIDE para depósitos enviados desde junio de 2018 (según `config/casos/pxd018830.yaml`, se envió el 27-abr-2020) |
| Configuración | `config/casos/crc.yaml` | `config/casos/pxd011804.yaml` | `config/casos/pxd018830.yaml` y `config/casos/sdrf/pxd018830.sdrf.tsv` |
| Orden | `scripts/corrida_nocturna.sh` (o `make all-v3-7` y `make verificar`) | `make demo-pxd011804` | `make demo-pxd018830` |
| Certificado | `publicable`: 21 de 22 casillas en `pasa` y `alcance` en `desviacion_declarada`, igual que la corrida sellada | `publicable`, 10 de 10 casillas | `publicable`, 8 de 8 casillas (incluye `reproduce`) |
| Cambios en el núcleo | — | Ninguno | Ninguno |

Los DOI se comprobaron en Crossref el 30 de noviembre de 2026.

### PXD055218: corrida completa del caso colorrectal

Corrida del 30 de noviembre de 2026 (hora de Bogotá, UTC−5) desde `main` en
`9e53a2b`, en un Mac con Apple M4 (10 núcleos, 16 GB), macOS 27.2.1 y Python
3.14.3. Datos en un disco externo ExFAT, leídos sin modificarlos. Fuente:
`evidencias/RESUMEN-EVIDENCIAS.md` y `evidencias/pasos.tsv` de la carpeta de
salidas que escribe `scripts/corrida_nocturna.sh`.

| Paso | Código de salida | Segundos | Resultado |
|---|---|---|---|
| `make datos` | 0 | 9 | — |
| `make verificar-datos` | 0 | 1 | Única diferencia: `config/config.yaml`, documentada en el CHANGELOG 4.1.0 |
| SHA-1 de los 60 crudos (`scripts/crudos_solo_lectura.py`) | 0 | 1621 | 60 crudos, 0 distintos |
| `make lint` | 0 | 1 | `All checks passed!` |
| `make test` | 0 | 53 | 183 pasan, 8 omitidas |
| `make test-e2e` | 0 | 1 | 2 pasan |
| `make regresion-v1` | 0 | 12 | 4 pasan |
| `make v3-7` | 0 | 933 | Certificado `publicable` |
| `make verificar` | 2 | 2 | 0 de 35 métricas fuera; 282 ficheros señalados (ver abajo) |
| `scripts/comparar_salidas.py` | 0 | 0 | 76 idénticos, 125 sellos, 41 distintos |
| `make demo-pxd011804` (dos veces) | 0 y 0 | 19 y 17 | `publicable`, 10/10 las dos veces |

En la corrida sellada de referencia, `results/v3_7/corrida.json` registra
inicio a las 00:48:45Z y fin a las 01:04:00Z del 11 de noviembre de 2026
(915 s); en esta, la etapa `v3_7` tardó 933 s.

**Los 41 ficheros «distintos» no cambian ningún número.** Se revisaron uno a
uno frente a `results/v3_7`:

- 39 JSON difieren en el bloque `sello` (`commit`, `fecha_utc`,
  `sha256_enmiendas` y, en 27, `sha256_manifest_entradas`). En
  `multiverso.json` y `multiverso_v3_4.json` cambia además `r1_sha256`, que
  es la huella de `k1_sensibilidad_normalizacion.json`, un fichero con sello.
  En `controles_tejido.json`, `controles_v3_4.json` y `h6_origen_celular.json`
  la única diferencia restante es `NaN` frente a `NaN`. En `certificado.json`
  cambian las huellas de las fuentes, el inicio, el fin y el `pid`, y aparece
  el campo `heredadas_distintas: []` que añade la versión 4.1.0; el estado de
  las 22 casillas es el mismo.
- `manifest_entradas.sha256` registra la huella actual de
  `config/config.yaml` (cambio de `paths` documentado), el nuevo
  `config/casos/crc.yaml` y otra huella de lectura para
  `results/v3_7/crudos_integridad.tsv`; ese fichero de salida es idéntico
  byte a byte a la referencia.
- `gsea_tejido.tsv` cambia solo en el orden de las filas.

**Por qué `make verificar` salió con código 2.** El disco ExFAT guarda los
metadatos de macOS en ficheros AppleDouble `._*`. `scripts/comparar_con_referencia.py`
los contaba como ficheros de salida: 242 de los 282 señalados. Desde esta
versión los ignora (`tests/test_comparar_con_referencia.py`). Vuelto a correr
sobre las mismas salidas, informa 0 métricas y 40 ficheros fuera de la
referencia, todos de la lista anterior, y sigue saliendo con código 1: la
comparación por SHA-256 no distingue un sello de un número. La lectura número
a número es la de arriba.

### PXD011804: suero de colangiocarcinoma

- Entrada: `proteinGroups.txt` (3 325 792 bytes, SHA-256 fijado en el YAML).
- Matriz: 349 grupos leídos, 300 finales, 262 con gen único.
- Contrastes (evaluables / diferentes / equivalentes):
  colangiocarcinoma frente a sanos 190 / 0 / 50; colangiocarcinoma frente a
  fibrosis 191 / 0 / 42; fibrosis frente a sanos 194 / 0 / 94.
  Fuente: `config/casos/pxd011804_esperado.tsv`, que la casilla `reproduce`
  comprueba en cada corrida.
- Dos corridas del 30-nov-2026 (pasos `60-demo-1` y `60-demo-2` de la corrida
  completa): `publicable`, 10 de 10 casillas en las dos; 10 ficheros idénticos
  en bytes, 21 JSON que solo difieren en sello, fecha o `pid`, 0 distintos.

### PXD018830: tejido de cáncer de mama

- Entrada: `proteinGroups.txt` del FTP de PRIDE (52 723 048 bytes, SHA-256
  `234f64a1…`). El depósito no publica `checksum.txt`.
- Diseño: 21 tumores y 4 normales, todos lisado total (WTL). Las
  preparaciones FT de tumor no entran porque los normales no las tienen.
- Matriz: 7374 grupos leídos; se quitan 103 Reverse, 67 contaminantes
  potenciales y 45 «only identified by site»; quedan 7159, 6453 con gen único.
- Contraste tumor frente a sanos: 2091 evaluables, 82 diferentes,
  0 equivalentes, 7077 indeterminadas, 0 en conflicto. Con 4 normales no
  sale ninguna equivalente.
- Cordura: Spearman entre la t moderada y la t de Welch = 0,968; Welch + BH
  llama 146 proteínas que TREAT no llama.
- Tres corridas selladas el 30-nov-2026 (4,79 s, 3,38 s y 2,78 s): las tres
  `publicable`; la primera, sin cifras esperadas, con 7 de 7 casillas, y las
  dos siguientes con 8 de 8, incluida `reproduce`.
  `contraste_tumor_frente_a_sanos.tsv`, `cordura_tumor_frente_a_sanos.tsv` y
  `diseno.tsv` son idénticos byte a byte en las tres.
- Lo único que hizo falta fue el YAML y un SDRF propio. El SDRF comunitario
  del depósito (`PXD018830_community_annotated.sdrf.tsv`) describe las 25
  corridas DIA y no las columnas LFQ del `proteinGroups.txt`; el del caso se
  armó desde `experimentalDesignTemplate.txt` y `PRIDE_sample_INFO.xlsx` del
  mismo depósito (276 de 276 filas cruzadas por el nombre del fichero DDA).
- Fuente: `config/casos/pxd018830_esperado.tsv` (11 métricas) y el PR
  [#8](https://github.com/JancoDeveloper/OncoGO-CRC/pull/8).

## 2. Cinco ejes: qué limitación aborda el flujo

La revisión del estado del arte está en la sección 2.8 de la tesis. Esta tabla
resume, por eje, la limitación que allí se documenta y el mecanismo del
repositorio que la aborda.

| Eje | Limitación de los flujos existentes (tesis, 2.8.1) | Qué hace OncoGO-CRC | Dónde |
|---|---|---|---|
| Heterogeneidad de los datos | Las herramientas trabajan sobre la matriz de una plataforma y dejan al analista las reglas de normalización e imputación | Un lector por formato, con sus reglas declaradas en el YAML del caso; las matrices no se fusionan | `nucleo/lectores.py`, `matriz.formato` |
| Cohortes independientes | Lo habitual es integrar las cohortes y corregir el lote, lo que supone poder separar lote y biología | Cada cohorte se analiza por separado y se comparan signos y clases | Etapa `v3_7`; `v3/concordancia.py` |
| Inferencia estadística | Se prueba la diferencia contra cero; un resultado no significativo no permite afirmar que no hay cambio | TREAT con un umbral y TOST: cada proteína queda diferente, equivalente o indeterminada | `nucleo/inferencia.py`, `utils/moderated.py` |
| Robustez (ML y multiverso) | El aprendizaje automático se usa para separar grupos, no para comprobar confusión técnica; el multiverso no es una salida de la ejecución | Modelos de control técnico y multiverso dentro de la corrida | `v3/ml_suero.py`, `stages/v3_4.py` (bloque CRC) |
| Reproducibilidad | Repetir la ejecución no comprueba que dé lo mismo | Sellos por fichero, vigilante de lecturas, cifras esperadas (`reproduce`) y certificado | `nucleo/certificado.py`, `nucleo/integridad.py`, `utils/sello.py` |

En los tres casos de la sección 1 funcionan los ejes de heterogeneidad
(dos formatos de entrada distintos), inferencia y reproducibilidad. El
análisis de cohortes independientes, los modelos de control técnico y el
multiverso solo están en el bloque CRC.

## 3. Qué es reutilizable y qué es del caso

- **Núcleo reutilizable** (`src/oncogo_crc/nucleo/`) y la etapa genérica
  `caso` (`src/oncogo_crc/stages/caso.py`): integridad SHA-256, certificado,
  inferencia TREAT + TOST, diseño desde SDRF, lectores y mapeo a gen único.
  No saben de qué enfermedad se trata.
- **Específico de cada caso** (`config/casos/<id>.yaml`): fuentes con su
  huella, formato de la matriz, diseño, contrastes, márgenes, entradas y
  casillas del certificado. Es también el preregistro del caso.
- **Bloque CRC**: H5–H10, multiverso, enriquecimiento GO, integración tejido
  → suero y modelos de control técnico. Son preguntas del caso colorrectal.

La clasificación de los 32 componentes está en
[`docs/adaptacion.md`](adaptacion.md#componentes-genérico-parametrizable-o-específico).

## 4. Cómo agregar un conjunto nuevo

Con el ejemplo de PXD018830:

1. **Elegir los datos.** Un depósito público con una matriz ya cuantificada en
   un formato soportado (sección 5) y al menos 3 muestras por grupo
   (`analisis.min_n: 3`).
2. **Escribir el YAML.** Copiar `config/casos/pxd011804.yaml` a
   `config/casos/<id>.yaml` y cambiar `id`, `fuentes` (URL, SHA-256, bytes,
   licencia), `matriz` (formato, columna de identificador, plantilla de
   columna) y `analisis` (márgenes y contrastes).
3. **Escribir el SDRF** en `config/casos/sdrf/<id>.sdrf.tsv`. Revisar que
   `assay name` coincida con las columnas de la matriz: en PXD018830 el SDRF
   comunitario describía otras corridas y hubo que armar uno propio.
4. **Fijar el plan antes de mirar resultados.** Hacer commit del YAML y del
   SDRF: el YAML se sella como preregistro.
5. **Añadir la descarga al `Makefile`** (opcional) y una prueba como
   `tests/test_caso_pxd018830.py`.
6. **Correr** con el árbol de git limpio:
   `make descargar-caso caso CASO=<id>`.
7. **Registrar las cifras esperadas** de la primera corrida aceptada en
   `config/casos/<id>_esperado.tsv`, hacer commit y volver a correr hasta que
   `reproduce` pase.

La salida queda en `workspace/results/casos/<id>/` y el certificado en
`certificado.json`.

## 5. Formatos de entrada

| Formato | Valor en el YAML | Estado | Comprobado con |
|---|---|---|---|
| MaxQuant `proteinGroups.txt` (LFQ o intensidad) | `maxquant_protein_groups` | Soportado | PXD011804 y PXD018830 (datos reales) |
| DIA-NN `pg_matrix` | `diann_pg_matrix` | Soportado | Pruebas del núcleo (`tests/test_nucleo.py`) |
| Matriz log2 ya calculada (p. ej. TMT pareado) | `matriz_log2_tsv` | Soportado | Datos sintéticos (`tests/test_caso_pareado_tmt.py`) |
| Informe largo de DIA-NN con filtros por valor q | — | Solo en el bloque CRC (`utils/dia_nn_plasma.py`) | PXD055218 |
| TMT de varios plexes con canal de referencia | — | Pendiente: normalizar antes o añadir un lector | — |
| FragPipe (`combined_protein.tsv`) | — | Pendiente: lector nuevo en `nucleo/lectores.py` | — |
| Spectronaut | — | Pendiente | — |
| Proteome Discoverer | — | Pendiente | — |

## 6. Aporte bioinformático

El flujo no propone un método estadístico nuevo. Lo que aporta es reunir en
una misma ejecución el análisis por plataforma sin fusionar matrices, la
clasificación en diferente, equivalente o indeterminada, el control de
confusión técnica, el multiverso y una verificación interna que exige
reproducir cifras esperadas antes de declarar un resultado publicable. Desde
la versión 4.1.0, la parte de lectura, inferencia y verificación está separada
del caso y se aplicó sin cambiar código a dos enfermedades más y a una matriz
distinta (tejido).

## 7. Lo que no está probado

- El formato `diann_pg_matrix` no se ha corrido con un conjunto público real.
- Ningún caso con más de dos grupos por contraste, covariables o lotes: el
  núcleo compara dos grupos.
- Las ejecuciones de este documento se hicieron en un solo equipo (macOS,
  Apple M4). No hay integración continua.
- La etiqueta v4.1.0 no existe todavía.
