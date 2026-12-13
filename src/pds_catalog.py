#!/usr/bin/env python3
"""Metadata-only discovery of NASA PDS MESSENGER MDIS WAC CDR 11-filter sequences.

Strictly reads only PDS3 attached header metadata (observation geometry, filter
wavelengths, target name, sequence name) — never pixel arrays or flux statistics —
to preserve blinding before FREEZE.md is committed.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

import requests

PDS_BASE = "https://planetarydata.jpl.nasa.gov/img/data/messenger/MSGRMDS_2001/CDR"
HEADERS = {"User-Agent": "curl/8.4.0"}
NARROWBAND_FILTERS = tuple("ACDEFGHIJKL")

META_KEYS = (
    "TARGET_NAME",
    "MISSION_PHASE_NAME",
    "SEQUENCE_NAME",
    "OBSERVATION_ID",
    "FILTER_NAME",
    "FILTER_NUMBER",
    "CENTER_FILTER_WAVELENGTH",
    "BANDWIDTH",
    "START_TIME",
    "PHASE_ANGLE",
    "INCIDENCE_ANGLE",
    "EMISSION_ANGLE",
    "LINES",
    "LINE_SAMPLES",
    "DATA_QUALITY_ID",
    "EXPOSURE_DURATION",
    "PIXELBIN",
)


def parse_pds3_meta(header_bytes: bytes) -> Dict[str, str]:
    text = header_bytes.decode("latin1", errors="ignore")
    out: Dict[str, str] = {}
    for key in META_KEYS:
        m = re.search(rf"^\s*(?:MESS:)?{key}\s*=\s*(.+)$", text, re.M)
        if m:
            out[key] = m.group(1).strip().strip('"').strip()
    return out


def fetch_header_meta(day_dir: str, filename: str) -> Dict[str, str]:
    url = f"{PDS_BASE}/{day_dir}/{filename}"
    r = requests.get(url, headers={**HEADERS, "Range": "bytes=0-12287"}, timeout=30)
    r.raise_for_status()
    return parse_pds3_meta(r.content)


def list_if_files(day_dir: str) -> List[Tuple[int, str, str]]:
    url = f"{PDS_BASE}/{day_dir}/"
    r = requests.get(url, headers=HEADERS, timeout=30)
    r.raise_for_status()
    files = sorted(set(re.findall(r'href="(CW\d+[A-Z]_IF_\d+\.IMG)"', r.text)))
    out = []
    for f in files:
        m = re.match(r"CW(\d+)([A-Z])_IF_", f)
        if m:
            out.append((int(m.group(1)), m.group(2), f))
    return out


def extract_11filter_stacks(
    day_dir: str, files: List[Tuple[int, str, str]], max_gap_s: int = 120
) -> List[Dict]:
    """Partition narrowband IF files into clean 11-filter (ACDEFGHIJKL) stacks."""
    narrow = [x for x in files if x[1] in NARROWBAND_FILTERS]
    stacks: List[Dict] = []
    cur: Dict[str, Tuple[int, str]] = {}
    last_t = None

    def flush():
        if len(cur) == 11:
            times = [v[0] for v in cur.values()]
            stacks.append(
                {
                    "day_dir": day_dir,
                    "t_start": min(times),
                    "t_end": max(times),
                    "span_s": max(times) - min(times),
                    "files": {k: v[1] for k, v in sorted(cur.items())},
                }
            )

    for t, flt, fname in narrow:
        if last_t is not None and ((t - last_t) > max_gap_s or flt in cur):
            flush()
            cur = {}
        cur[flt] = (t, fname)
        last_t = t
    flush()
    return stacks


def main() -> None:
    # 1. Fetch official 11-filter specs from first Earth sequence
    day0_files = list_if_files("2005_214")
    stacks_214 = extract_11filter_stacks("2005_214", day0_files)
    print(f"2005_214: {len(stacks_214)} complete 11-filter stacks")
    print("\n=== 11 MDIS WAC NARROWBAND FILTERS (OFFICIAL PDS3 HEADERS) ===")
    filter_specs = {}
    for flt, fname in stacks_214[0]["files"].items():
        m = fetch_header_meta("2005_214", fname)
        wl = float(m["CENTER_FILTER_WAVELENGTH"].split()[0])
        bw = float(m["BANDWIDTH"].split()[0])
        filter_specs[flt] = {
            "filter_letter": flt,
            "filter_number": int(m["FILTER_NUMBER"]),
            "filter_name": m["FILTER_NAME"],
            "wavelength_nm": wl,
            "bandwidth_nm": bw,
        }
        print(
            f"  {flt} (F{m['FILTER_NUMBER']:>2}): {wl:6.1f} nm (BW {bw:4.1f} nm) "
            f"[{m['FILTER_NAME']}]"
        )

    # 2. Scan candidate days for Earth, Venus, Mercury
    candidate_days = [
        "2005_211",
        "2005_212",
        "2005_214",
        "2007_156",
        "2008_014",
        "2008_280",
    ]
    all_stacks = []
    print("\n=== COMPLETE 11-FILTER STACKS BY DAY ===")
    for d in candidate_days:
        fl = list_if_files(d)
        st = extract_11filter_stacks(d, fl)
        print(f"  {d}: {len(fl)} IF files -> {len(st)} complete 11-filter stacks")
        for idx, s in enumerate(st[:8]):
            rep_file = s["files"]["G"]  # 748 nm filter metadata only
            meta = fetch_header_meta(d, rep_file)
            s["meta"] = meta
            s["stack_id"] = f"{d}_s{idx:02d}_{s['t_start']}"
            all_stacks.append(s)
            print(
                f"    {s['stack_id']}: target={meta.get('TARGET_NAME')} "
                f"phase={meta.get('PHASE_ANGLE')} shape={meta.get('LINES')}x{meta.get('LINE_SAMPLES')} "
                f"span={s['span_s']}s seq={meta.get('SEQUENCE_NAME')}"
            )

    out_path = Path("data/metadata/pds_candidates.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps({"filters": filter_specs, "stacks": all_stacks}, indent=2)
    )
    print(f"\nWrote {len(all_stacks)} candidate stacks to {out_path}")


if __name__ == "__main__":
    main()
