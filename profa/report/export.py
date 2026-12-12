"""Everything from one run in a single ZIP: every table as CSV, an Excel workbook, the summary as JSON,
the report, the 3D scene and the chain files."""

from __future__ import annotations

import io
import json
import zipfile
from datetime import datetime
from typing import Any, Dict, Optional

import numpy as np
import pandas as pd

from profa import APP_NAME, APP_VERSION
from profa.report.tables import all_tables, summary


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, set):
        return sorted(o)
    return str(o)


def excel_workbook(tables: Dict[str, pd.DataFrame]) -> bytes:
    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine='openpyxl') as xw:
        for name, df in tables.items():
            df.to_excel(xw, sheet_name=name[:31], index=False)
    return buf.getvalue()


def build_zip(results: Dict[str, Any], structure_id: str, report_pdf: Optional[bytes] = None,
              scene_mvsj: Optional[str] = None, extra_files: Optional[Dict[str, bytes]] = None) -> bytes:
    tables = all_tables(results)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w', zipfile.ZIP_DEFLATED) as z:
        for name, df in tables.items():
            z.writestr(f"tables/{name}.csv", df.to_csv(index=False))
        z.writestr(f"{structure_id}_all_tables.xlsx", excel_workbook(tables))
        z.writestr("summary.json", json.dumps({'tool': f"{APP_NAME} {APP_VERSION}", 'created': datetime.now().isoformat(),
                                               **summary(results)}, indent=2, default=_json_default))
        if report_pdf:
            z.writestr(f"{structure_id}_report.pdf", report_pdf)
        if scene_mvsj:
            z.writestr(f"{structure_id}_scene.mvsj", scene_mvsj)
        for name, data in (extra_files or {}).items():
            z.writestr(name, data)
        z.writestr("README.txt", f"{APP_NAME} {APP_VERSION} results for {structure_id}\n\n"
                   "tables/       one CSV file per analysis (same content as the Excel workbook)\n"
                   "summary.json  key values of the run\n"
                   "*_report.pdf report with figures and notes on reading them (if included)\n"
                   "*_scene.mvsj  3D scene in MolViewSpec; open at https://molstar.org/viewer (File > Open)\n"
                   "chains/       one coordinate file per chain (if included)\n")
    return buf.getvalue()
