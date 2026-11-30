from __future__ import annotations

import argparse
import sys
from pathlib import Path

from oncogo_crc.pipeline.registry import EXCLUDED_FROM_ALL, STAGE_ORDER, STAGES
from oncogo_crc.settings import load_settings
from oncogo_crc.utils import run_manifest


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="oncogo-crc",
        description="OncoGO-CRC v4 — flujo bioinformático de la corrida v3.7 (tejido y suero, caso CRC).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    runp = sub.add_parser("run", help="Ejecuta una o todas las etapas del pipeline.")
    runp.add_argument(
        "--stage",
        choices=STAGE_ORDER + ["all"],
        default="all",
        help="Etapa concreta o `all` (solo v3_7). certified_inference y certification regeneran las entradas v1.",
    )
    runp.add_argument(
        "--demo",
        action="store_true",
        help="Genera datos sintéticos y metadatos runtime para validar el flujo sin CPTAC/PRIDE.",
    )
    runp.add_argument(
        "--caso",
        default=None,
        help=(
            "Caso de estudio: id (crc, pxd011804) o ruta a config/casos/<id>.yaml. "
            "Por defecto ONCOGO_CASO o crc. La etapa `caso` corre un caso genérico."
        ),
    )
    runp.add_argument("--root", type=Path, default=None, help="Raíz del repositorio (por defecto: auto-detectada).")
    runp.add_argument(
        "--data-workspace",
        type=Path,
        default=None,
        help=(
            "Directorio de escritura: results/v3_7, reports/ y data/processed. "
            "Alternativa: ONCOGO_CRC_DATA_WORKSPACE o paths.data_workspace."
        ),
    )
    runp.add_argument(
        "--data-dir",
        type=Path,
        default=None,
        help=(
            "Directorio de solo lectura con data/raw, metadata, external y results/certified. "
            "Alternativa: ONCOGO_DATA_DIR o paths.data_dir. No se copia ni se escribe ahí."
        ),
    )

    args = parser.parse_args(argv)
    if args.command != "run":
        parser.print_help()
        return 2

    settings = load_settings(
        args.root,
        demo=args.demo,
        data_workspace=args.data_workspace,
        data_dir=args.data_dir,
        caso=args.caso,
    )
    if args.stage == "all":
        order = [s for s in STAGE_ORDER if s not in EXCLUDED_FROM_ALL]
    else:
        order = [args.stage]
    run_manifest.init_run(settings, stage_order=order)
    try:
        for name in order:
            print(f"\n=== [{name}] ===")
            STAGES[name](settings)
    finally:
        run_manifest.finalize_run(settings)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
