"""Certificado de una corrida: casillas genéricas y emisión.

Una casilla es un dict con nombre, fuente, ruta, criterio, valor y estado.
``emitir`` marca «falla» si la fuente no existe o está vacía y decide
publicable / no_publicable. Las casillas de este módulo no dependen del caso;
las del caso (hipótesis, paneles, cohortes) las arma cada caso y se añaden
después (para CRC: oncogo_crc.v3.cierre_v37.casillas_de_esta_corrida).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

from oncogo_crc.nucleo.integridad import sha256 as _sha256
from oncogo_crc.utils.sello import escribir_sello

CAMPOS_SELLO = (
    "commit", "arbol_limpio", "sha256_preregistro", "sha256_enmiendas",
    "sha256_manifest_entradas", "etapa",
)


# --- Emisión -------------------------------------------------------------------

def emitir(casillas: list[dict], prohibidas: list[str]) -> dict:
    salida = []
    alguna_falla = False
    for casilla in casillas:
        estado = casilla["estado"]
        ruta = casilla.get("ruta")
        sha = None
        if ruta is not None:
            path = Path(ruta)
            if not path.is_file() or path.stat().st_size == 0:
                estado = "falla"
            else:
                sha = _sha256(path)
        if estado == "falla":
            alguna_falla = True
        salida.append({
            "nombre": casilla["nombre"],
            "fuente": casilla.get("fuente"),
            "criterio": casilla.get("criterio"),
            "valor": casilla.get("valor"),
            "estado": estado,
            "sha256_fuente": sha,
        })
    estado_global = "no_publicable" if prohibidas or alguna_falla else "publicable"
    return {"estado": estado_global, "casillas": salida, "prohibidas": list(prohibidas)}


# --- Sellos y corrida ------------------------------------------------------------

def sellos_coinciden(salida: Path, etapa: str = "v3_7") -> dict:
    sellos = sorted(path for path in salida.glob("*.sello.json") if not path.name.startswith("._"))
    if not sellos:
        return {"estado": "falla", "motivo": "no hay sellos", "n": 0}
    claves = []
    for path in sellos:
        datos = json.loads(path.read_text(encoding="utf-8"))
        claves.append(tuple(datos.get(campo) for campo in CAMPOS_SELLO))
    if len(set(claves)) != 1 or claves[0][4] in (None, "") or claves[0][5] != etapa:
        return {"estado": "falla", "n": len(sellos), "motivo": "commit, manifiesto o etapa distintos"}
    return {"estado": "pasa", "n": len(sellos)}


def unificar_sellos(salida: Path, sello: dict) -> None:
    for path in salida.glob("*.sello.json"):
        if path.name.startswith("._"):
            continue
        escribir_sello(path, sello)
    escribir_sello(salida / "sello_corrida.json", sello)


def escribir_corrida(salida: Path, sello: dict, inicio: str, codigo: int | None, volcar=None) -> None:
    destino = salida / "corrida.json"
    previo = json.loads(destino.read_text(encoding="utf-8")) if destino.is_file() else {}
    payload = {
        "pid": os.getpid(),
        "inicio": previo.get("inicio", inicio),
        "fin": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) if codigo is not None else None,
        "codigo": codigo,
    }
    if volcar is None:
        from oncogo_crc.v3.salida import volcar_json as volcar
    volcar(payload, destino, sello)


def correr_tests(root: Path, salida: Path, rutas: list[str] | None = None) -> int:
    """pytest dentro de la corrida. ``rutas`` limita las pruebas (None: todas)."""
    proc = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "--tb=line", "-p", "no:cacheprovider", *(rutas or [])],
        cwd=root, capture_output=True, text=True, check=False,
    )
    (salida / "tests.txt").write_text(proc.stdout + proc.stderr, encoding="utf-8")
    return int(proc.returncode)


# --- Métricas esperadas ---------------------------------------------------------

def _leer_campo(path: Path, campo: str):
    if not path.is_file():
        return None
    if path.suffix == ".json":
        datos = json.loads(path.read_text(encoding="utf-8"))
        for parte in campo.split("."):
            if isinstance(datos, dict) and parte in datos:
                datos = datos[parte]
            else:
                return None
        return datos
    filtro, columna = campo.split("|", 1)
    clave, valor = filtro.split("=", 1)
    tabla = pd.read_csv(path, sep="\t")
    filas = tabla.loc[tabla[clave].astype(str).eq(valor)]
    if filas.empty or columna not in filas.columns:
        return None
    return filas.iloc[0][columna]


def comparar_esperado(salida: Path, esperado: Path) -> tuple[pd.DataFrame, bool]:
    tabla = pd.read_csv(esperado, sep="\t", dtype=str)
    filas = []
    todo = True
    for fila in tabla.itertuples(index=False):
        valor = _leer_campo(salida / fila.fichero, fila.campo)
        try:
            dentro = abs(float(valor) - float(fila.valor)) <= float(fila.tolerancia)
        except (TypeError, ValueError):
            dentro = str(valor) == str(fila.valor)
        todo = todo and dentro
        filas.append({
            "metrica": fila.metrica, "valor_esperado": fila.valor, "valor_esta_corrida": valor,
            "fichero": fila.fichero, "campo": fila.campo, "tolerancia": fila.tolerancia,
            "dentro_de_tolerancia": dentro,
        })
    return pd.DataFrame(filas), todo


# --- Casillas genéricas ---------------------------------------------------------

def casilla_entradas(salida: Path, lecturas: list[dict], heredadas: list[dict] | None = None, prefijo: str = "") -> dict:
    """Cada entrada declarada tiene SHA-256 y ninguna lectura queda fuera del manifiesto.

    ``heredadas`` (opcional) son las filas de integridad.comparar_huellas: si
    alguna no coincide con la huella sellada, la casilla falla.
    """
    manifiesto = salida / "manifest_entradas.sha256"
    ausentes = [
        linea for linea in manifiesto.read_text(encoding="utf-8").splitlines() if linea.startswith("AUSENTE")
    ] if manifiesto.is_file() else ["falta el manifiesto"]
    no_declaradas = [ev["ruta"] for ev in lecturas if ev.get("declarada") == "no_declarada" and ev.get("clase") != "prohibida"]
    valor = {"ausentes": ausentes, "no_declaradas": len(no_declaradas)}
    distintas = []
    if heredadas is not None:
        distintas = [f["ruta"] for f in heredadas if f.get("estado") != "coincide"]
        valor["heredadas_distintas"] = distintas
    return {
        "nombre": "entradas", "fuente": f"{prefijo}manifest_entradas.sha256", "ruta": manifiesto,
        "criterio": "cada entrada declarada tiene sha256 y ninguna lectura del vigilante queda fuera del manifiesto",
        "valor": valor,
        "estado": "pasa" if not ausentes and not no_declaradas and not distintas else "falla",
    }


def casilla_sellos(salida: Path, etapa: str, prefijo: str = "") -> dict:
    resultado = sellos_coinciden(salida, etapa)
    return {
        "nombre": "sellos", "fuente": f"{prefijo}sello_corrida.json", "ruta": salida / "sello_corrida.json",
        "criterio": "todos los sellos comparten commit, árbol, preregistro y manifiesto",
        "valor": resultado, "estado": resultado["estado"],
    }


def casilla_corrida_unica(salida: Path, prefijo: str = "") -> dict:
    corrida = json.loads((salida / "corrida.json").read_text(encoding="utf-8")) if (salida / "corrida.json").is_file() else {}
    pasa = corrida.get("pid") == os.getpid() and corrida.get("inicio") and corrida.get("fin") and corrida.get("codigo") == 0
    return {
        "nombre": "corrida_unica", "fuente": f"{prefijo}corrida.json", "ruta": salida / "corrida.json",
        "criterio": "el mismo proceso escribe el pid, el inicio, el fin y el código 0",
        "valor": corrida, "estado": "pasa" if pasa else "falla",
    }


def casilla_alcance(fuente: str, ruta: Path, no_ejecutado) -> dict:
    """Lo que el plan declara no ejecutado es una desviación declarada, no un resultado."""
    return {
        "nombre": "alcance", "fuente": fuente, "ruta": ruta,
        "criterio": "lo que la enmienda declara no ejecutado es desviación, no un resultado",
        "valor": sorted(no_ejecutado or {}), "estado": "desviacion_declarada" if no_ejecutado else "falla",
    }


def casilla_reproduce(salida: Path, fuente: str, esperado: Path, sello: dict, volcar_tsv) -> dict:
    changelog, reproduce = comparar_esperado(salida, esperado)
    volcar_tsv(changelog, salida / "changelog_numeros.tsv", sello)
    return {
        "nombre": "reproduce", "fuente": fuente, "ruta": esperado,
        "criterio": f"cada métrica de {fuente} coincide dentro de su tolerancia",
        "valor": {"n": int(len(changelog)), "fuera": int((~changelog["dentro_de_tolerancia"]).sum()) if len(changelog) else None},
        "estado": "pasa" if reproduce else "falla",
    }


def casilla_tests(salida: Path, tests_codigo: int, omision_admitida: str = "ONCOGO_REGRESION_V1", prefijo: str = "") -> dict:
    texto = (salida / "tests.txt").read_text(encoding="utf-8") if (salida / "tests.txt").is_file() else ""
    saltados = [linea for linea in texto.splitlines() if "SKIPPED" in linea and omision_admitida not in linea]
    return {
        "nombre": "tests", "fuente": f"{prefijo}tests.txt", "ruta": salida / "tests.txt",
        "criterio": "pytest termina en 0. La única omisión admitida es reejecutar v1, que pide ONCOGO_REGRESION_V1=1",
        "valor": {"codigo": tests_codigo}, "estado": "pasa" if tests_codigo == 0 and not saltados else "falla",
    }


def casilla_fichero(nombre: str, salida: Path, fichero: str, campo: str, fuente_prefijo: str = "") -> dict:
    """La fuente existe; el valor es un campo del JSON. Base de las casillas de un caso."""
    ruta = salida / fichero
    valor = None
    if ruta.is_file():
        valor = json.loads(ruta.read_text(encoding="utf-8")).get(campo)
    return {"nombre": nombre, "fuente": f"{fuente_prefijo}{fichero}", "ruta": ruta,
            "criterio": "el fichero de esta corrida existe", "valor": valor, "estado": "pasa"}


def casilla_sin_mezcla(salida: Path, prohibidas: list[str], fuente: str) -> dict:
    return {
        "nombre": "sin_mezcla", "fuente": fuente, "ruta": salida / Path(fuente).name,
        "criterio": "el vigilante no vio lecturas prohibidas", "valor": prohibidas[:5], "estado": "falla",
    }
