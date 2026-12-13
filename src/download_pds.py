#!/usr/bin/env python3
"""Download real NASA PDS MESSENGER MDIS WAC CDR I/F 11-filter stacks and log SHA-256 manifest.

Selected stacks (metadata-only selection from data/metadata/pds_candidates.json):
- EARTH (2005 flyby, 2005_214): 6 complete 11-filter stacks (66 IMG files)
- VENUS (2007 flyby, 2007_156): 6 complete 11-filter stacks (66 IMG files)
- MERCURY (2008 flyby 1, 2008_014): 6 complete 11-filter stacks (66 IMG files)
- MOON (2005 cal, 2005_212): 3 complete 11-filter stacks (33 IMG files, extra airless abiotic control)

Total: 21 stacks = 231 real NASA PDS calibrated I/F .IMG files.
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import requests

PDS_BASE = "https://planetarydata.jpl.nasa.gov/img/data/messenger/MSGRMDS_2001/CDR"
HEADERS = {"User-Agent": "curl/8.4.0"}

SELECTED_STACK_IDS = [
    # Earth 2005 flyby (all 6 complete 11-filter stacks)
    "2005_214_s00_31477633",
    "2005_214_s01_31477993",
    "2005_214_s02_31489448",
    "2005_214_s03_31489808",
    "2005_214_s04_31507148",
    "2005_214_s05_31507508",
    # Venus 2007 flyby (all 6 complete 11-filter stacks)
    "2007_156_s00_89565626",
    "2007_156_s01_89570786",
    "2007_156_s02_89570906",
    "2007_156_s03_89571515",
    "2007_156_s04_89571610",
    "2007_156_s05_89571705",
    # Mercury 2008 flyby 1 (6 complete 11-filter stacks spanning phase 57.5-121.9 deg)
    "2008_014_s00_108820007",
    "2008_014_s01_108825359",
    "2008_014_s03_108825539",
    "2008_014_s05_108826335",
    "2008_014_s06_108827278",
    "2008_014_s07_108827335",
    # Moon 2005 radiometric cal (3 unbinned 1024x1024 stacks, extra airless abiotic control)
    "2005_212_s00_31255684",
    "2005_212_s01_31255984",
    "2005_212_s02_31256284",
]


def download_one(task: Tuple[str, str, str, str, Path]) -> Dict:
    stack_id, day_dir, flt, fname, out_dir = task
    url = f"{PDS_BASE}/{day_dir}/{fname}"
    local_path = out_dir / day_dir / fname
    local_path.parent.mkdir(parents=True, exist_ok=True)

    if not local_path.exists() or local_path.stat().st_size == 0:
        for attempt in range(4):
            try:
                r = requests.get(url, headers=HEADERS, timeout=60, stream=True)
                r.raise_for_status()
                tmp = local_path.with_suffix(".tmp")
                with tmp.open("wb") as fh:
                    for chunk in r.iter_content(chunk_size=131072):
                        if chunk:
                            fh.write(chunk)
                tmp.rename(local_path)
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 ** attempt)

    h = hashlib.sha256()
    size = 0
    with local_path.open("rb") as fh:
        while True:
            buf = fh.read(131072)
            if not buf:
                break
            h.update(buf)
            size += len(buf)

    return {
        "stack_id": stack_id,
        "day_dir": day_dir,
        "filter": flt,
        "filename": fname,
        "url": url,
        "relpath": f"data/raw/{day_dir}/{fname}",
        "bytes": size,
        "sha256": h.hexdigest(),
    }


def main() -> None:
    cand_path = Path("data/metadata/pds_candidates.json")
    cand = json.loads(cand_path.read_text())
    by_id = {s["stack_id"]: s for s in cand["stacks"]}

    tasks: List[Tuple[str, str, str, str, Path]] = []
    out_dir = Path("data/raw")
    selected_meta = []
    for sid in SELECTED_STACK_IDS:
        s = by_id[sid]
        selected_meta.append(
            {
                "stack_id": sid,
                "day_dir": s["day_dir"],
                "target": s["meta"]["TARGET_NAME"],
                "mission_phase": s["meta"].get("MISSION_PHASE_NAME"),
                "sequence_name": s["meta"].get("SEQUENCE_NAME"),
                "start_time": s["meta"].get("START_TIME"),
                "phase_angle": s["meta"].get("PHASE_ANGLE"),
                "lines": int(s["meta"]["LINES"]),
                "line_samples": int(s["meta"]["LINE_SAMPLES"]),
                "span_s": s["span_s"],
                "files": s["files"],
            }
        )
        for flt, fname in sorted(s["files"].items()):
            tasks.append((sid, s["day_dir"], flt, fname, out_dir))

    print(f"Downloading {len(tasks)} real NASA PDS MDIS WAC CDR I/F files across {len(SELECTED_STACK_IDS)} stacks...")
    t0 = time.time()
    records = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for i, rec in enumerate(ex.map(download_one, tasks), 1):
            records.append(rec)
            if i % 33 == 0 or i == len(tasks):
                print(f"  [{i:3d}/{len(tasks)}] elapsed={time.time()-t0:.1f}s last={rec['filename']} ({rec['bytes']} B)")

    records.sort(key=lambda r: (r["stack_id"], r["filter"]))
    total_bytes = sum(r["bytes"] for r in records)
    manifest = {
        "source": "NASA PDS Imaging Node MSGRMDS_2001/CDR (MESS-E/V/H-MDIS-4-CDR-CALDATA-V1.0)",
        "base_url": PDS_BASE,
        "filters": cand["filters"],
        "n_stacks": len(selected_meta),
        "n_files": len(records),
        "total_bytes": total_bytes,
        "stacks": selected_meta,
        "files": records,
    }
    manifest_path = Path("data/metadata/manifest.json")
    manifest_path.write_text(json.dumps(manifest, indent=2))
    print(f"Done! {len(records)} files, {total_bytes/1e6:.1f} MB, manifest -> {manifest_path}")


if __name__ == "__main__":
    main()
