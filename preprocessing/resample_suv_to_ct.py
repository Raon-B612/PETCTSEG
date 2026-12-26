#!/usr/bin/env python3
"""
Resample SUV to CT grid (PET_*.nii.gz) -- resampling step only.

Input CSV required columns: ct, suv, pet
  ct  : existing CT_*.nii.gz
  suv : existing SUV_*.nii.gz
  pet : output PET_*.nii.gz (always (re)generated and overwritten)
  (extra columns such as subjid are allowed and carried into the logs)

Logic is identical to the Step 3 of the full PET/CT pipeline:
  sitk.Resample(suv, ct, identity transform, linear, 0.0, float32)

Outputs
  ~/Documents/PETCTSEG/scripts/logs/resample_suv_qc.csv    : one row per input row
  ~/Documents/PETCTSEG/scripts/logs/resample_suv_error.csv : failed rows (step + message)
Default input CSV: ~/Documents/PETCTSEG/scripts/prep/resample_suv_prep.csv
"""
from __future__ import annotations

import argparse
import gc
import os
import re
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import psutil
import SimpleITK as sitk
from tqdm import tqdm


def get_script_dir() -> Path:
    try:
        return Path(__file__).resolve().parent
    except NameError:
        return Path(sys.argv[0]).resolve().parent


SCRIPT_DIR = get_script_dir()
# Fixed absolute locations, independent of where this script file lives
CSV_INPUT_PATH = Path("~/Documents/PETCTSEG/scripts/prep/resample_suv_prep.csv").expanduser()
LOGS_DIR = Path("~/Documents/PETCTSEG/scripts/logs").expanduser()
ERROR_LOG_PATH = LOGS_DIR / "resample_suv_error.csv"
QC_LOG_PATH = LOGS_DIR / "resample_suv_qc.csv"

REQUIRED_COLS = ["ct", "suv", "pet"]
GB = 1024 ** 3


class StepError(Exception):
    def __init__(self, step: str, msg: str):
        super().__init__(msg)
        self.step = step


def format_exception_msg(err: Exception) -> str:
    msg = str(err)
    if "Exception thrown in SimpleITK" in msg or "itk::error" in msg.lower():
        m = re.search(r"itk::ERROR:\s*(?:[A-Za-z0-9_]+\([^)]*\):\s*)?([^\n\r]+)", msg, re.IGNORECASE)
        if m:
            return f"SimpleITK Error: {m.group(1).strip()}"
    return " ".join(msg.split())


def tmp_sibling(final_path: Path) -> Path:
    return final_path.parent / f".tmp_{os.getpid()}_{final_path.name}"


def resample_to_ct(suv_path: Path, ct_path: Path, pet_out: Path, qc: dict) -> None:
    step = "resample"
    pet_img = sitk.ReadImage(str(suv_path))
    ct_img = sitk.ReadImage(str(ct_path))

    if pet_img.GetDimension() == 4:
        if pet_img.GetSize()[3] != 1:
            raise StepError(step, f"Unsupported multi-frame 4D PET (frames={pet_img.GetSize()[3]})")
        pet_img = pet_img[:, :, :, 0]
    if pet_img.GetDimension() != 3:
        raise StepError(step, f"Invalid PET dimension: {pet_img.GetDimension()}D")
    if ct_img.GetDimension() == 4 and ct_img.GetSize()[3] == 1:
        ct_img = ct_img[:, :, :, 0]
    if ct_img.GetDimension() != 3:
        raise StepError(step, f"Invalid CT dimension: {ct_img.GetDimension()}D")

    stat = sitk.MinimumMaximumImageFilter()
    stat.Execute(pet_img)
    orig_max = stat.GetMaximum()
    qc["pet_matrix"] = "x".join(map(str, pet_img.GetSize()))
    qc["suv_max_native"] = round(float(orig_max), 4)

    res = sitk.Resample(pet_img, ct_img, sitk.Transform(), sitk.sitkLinear, 0.0, sitk.sitkFloat32)

    checks = [
        ("Size", res.GetSize() == ct_img.GetSize()),
        ("Spacing", np.allclose(res.GetSpacing(), ct_img.GetSpacing(), atol=1e-4)),
        ("Origin", np.allclose(res.GetOrigin(), ct_img.GetOrigin(), atol=1e-4)),
        ("Direction", np.allclose(res.GetDirection(), ct_img.GetDirection(), atol=1e-4)),
    ]
    for name, ok in checks:
        if not ok:
            raise StepError(step, f"Geometric mismatch in {name} between resampled PET and CT")

    stat.Execute(res)
    res_max = stat.GetMaximum()
    qc["ct_matrix"] = "x".join(map(str, ct_img.GetSize()))
    qc["suv_max_resampled"] = round(float(res_max), 4)
    if orig_max > 0 and res_max <= 0:
        raise StepError(step, "Zero spatial overlap: resampled PET is entirely blank")

    del pet_img, ct_img
    pet_out.parent.mkdir(parents=True, exist_ok=True)
    tmp = tmp_sibling(pet_out)
    try:
        sitk.WriteImage(res, str(tmp), useCompression=True)
        if not tmp.is_file() or tmp.stat().st_size == 0:
            raise StepError(step, "Resampled output is missing or 0 bytes")
        os.replace(tmp, pet_out)
    finally:
        if tmp.exists():
            tmp.unlink()
    del res


def process_row(idx: int, row: dict) -> tuple[dict, dict | None]:
    sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
    qc: dict = {"_idx": idx}
    if "subjid" in row:
        qc["subjid"] = row.get("subjid")
    qc.update({"ct": row.get("ct"), "suv": row.get("suv"), "pet": row.get("pet")})
    step = "input"

    try:
        for k in REQUIRED_COLS:
            v = row.get(k)
            if v is None or pd.isna(v) or str(v).strip() == "":
                raise StepError("input", f"Missing value in column '{k}'")

        ct_path = Path(str(row["ct"]).strip())
        suv_path = Path(str(row["suv"]).strip())
        pet_out = Path(str(row["pet"]).strip())

        if not ct_path.is_file():
            raise StepError("input", f"CT file not found: {ct_path}")
        if not suv_path.is_file():
            raise StepError("input", f"SUV file not found: {suv_path}")

        step = "resample"
        resample_to_ct(suv_path, ct_path, pet_out, qc)
        qc["status"] = "ok"
        return qc, None

    except Exception as e:
        err_step = e.step if isinstance(e, StepError) else step
        msg = str(e) if isinstance(e, StepError) else format_exception_msg(e)
        qc["status"] = f"failed:{err_step}"
        return qc, {**row, "step": err_step, "error_msg": msg}
    finally:
        gc.collect()


def default_workers() -> int:
    phys = psutil.cpu_count(logical=False) or os.cpu_count() or 2
    avail_gb = psutil.virtual_memory().available / GB
    return max(1, min(4, phys - 2, int(avail_gb // 4)))


def make_executor(n: int) -> ProcessPoolExecutor:
    try:
        return ProcessPoolExecutor(max_workers=n, max_tasks_per_child=1)
    except TypeError:
        return ProcessPoolExecutor(max_workers=n)


def main() -> None:
    ap = argparse.ArgumentParser(description="Resample SUV to CT grid -> PET (always overwrite)")
    ap.add_argument("--csv", type=Path, default=CSV_INPUT_PATH, help=f"input CSV (default {CSV_INPUT_PATH})")
    ap.add_argument("--workers", type=int, default=None, help="number of worker processes (default: auto)")
    args = ap.parse_args()

    if not args.csv.exists():
        sys.exit(f"[ERROR] Input CSV not found: {args.csv}")

    df = pd.read_csv(args.csv, dtype=str)
    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        sys.exit(f"[ERROR] CSV missing columns: {missing}")

    n_workers = args.workers or default_workers()
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    rows = df.to_dict("records")

    print(f"Rows: {len(rows)} | workers: {n_workers} | overwrite: always | "
          f"RAM available: {psutil.virtual_memory().available / GB:.1f} GB")

    qc_records, error_records = [], []
    with make_executor(n_workers) as ex:
        futures = {ex.submit(process_row, i, r): (i, r) for i, r in enumerate(rows)}
        with tqdm(total=len(futures), desc="Resample", unit="row") as pbar:
            for fut in as_completed(futures):
                i, row = futures[fut]
                try:
                    qc, err = fut.result()
                    qc_records.append(qc)
                    if err:
                        error_records.append(err)
                except Exception as e:  # worker crash (e.g. out of memory)
                    error_records.append({**row, "step": "worker", "error_msg": format_exception_msg(e)})
                    qc_records.append({"_idx": i, "ct": row.get("ct"), "suv": row.get("suv"),
                                       "pet": row.get("pet"), "status": "failed:worker"})
                pbar.update(1)
                pbar.set_postfix(failed=len(error_records))

    qc_df = pd.DataFrame(qc_records)
    if not qc_df.empty:
        qc_df = qc_df.sort_values("_idx").drop(columns="_idx")
    qc_df.to_csv(QC_LOG_PATH, index=False)
    print(f"[i] QC table: {QC_LOG_PATH}")

    if error_records:
        pd.DataFrame(error_records).to_csv(ERROR_LOG_PATH, index=False)
        print(f"[!] {len(error_records)} failed rows -> {ERROR_LOG_PATH}")
    else:
        if ERROR_LOG_PATH.exists():
            ERROR_LOG_PATH.unlink()
        print("[+] All rows completed successfully.")


if __name__ == "__main__":
    main()
