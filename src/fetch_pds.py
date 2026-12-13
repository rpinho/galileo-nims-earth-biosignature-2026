"""Download selected NASA PDS Galileo NIMS QUB/QUT cubes and verify checksums.

Strictly blind: reads ONLY the PDS ASCII label header and verifies the
NASA PDS 32-bit unsigned checksum + SHA256 hash. Never inspects spectral values.
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

PDS_BASE = "https://pds-imaging.jpl.nasa.gov/data"

SELECTED_CUBES = [
    # Venus (GO_1101, Feb 1990, LONG_MAP 408-band, dayside illuminated)
    ("VENUS", "GO_1101", "go-v-nims-3-tube-v1.0/go_1101/venus/vevlmb01.qut"),
    ("VENUS", "GO_1101", "go-v-nims-3-tube-v1.0/go_1101/venus/vevft202.qut"),
    ("VENUS", "GO_1101", "go-v-nims-3-tube-v1.0/go_1101/venus/vevft203.qut"),
    ("VENUS", "GO_1101", "go-v-nims-3-tube-v1.0/go_1101/venus/vevft210.qut"),
    ("VENUS", "GO_1101", "go-v-nims-3-tube-v1.0/go_1101/venus/vevft212.qut"),
    ("VENUS", "GO_1101", "go-v-nims-3-tube-v1.0/go_1101/venus/vevgli01.qut"),
    ("VENUS", "GO_1101", "go-v-nims-3-tube-v1.0/go_1101/venus/vevglb04.qut"),
    # Earth 1 (GO_1102, Dec 1990, LONG_MAP 408-band, global mosaics)
    ("EARTH", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/earth/e1wgms02.qub"),
    ("EARTH", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/earth/e1wgms07.qub"),
    ("EARTH", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/earth/e1wgm10a.qub"),
    ("EARTH", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/earth/e1wgms21.qub"),
    ("EARTH", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/earth/e1wgm24e.qub"),
    ("EARTH", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/earth/e1wgms30.qub"),
    # Earth 2 (GO_1103, Dec 1992, LONG_MAP 408-band, Andes + Australia + Global)
    ("EARTH", "GO_1103", "go-e-nims-3-tube-v1.0/go_1103/earth/e2wandes.qut"),
    ("EARTH", "GO_1103", "go-e-nims-3-tube-v1.0/go_1103/earth/e2wausie.qub"),
    ("EARTH", "GO_1103", "go-e-nims-3-tube-v1.0/go_1103/earth/e2wgms03.qub"),
    # Moon 1 (GO_1102, Dec 1990, LONG_MAP 408-band)
    ("MOON", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/moon/e1liod10.qub"),
    ("MOON", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/moon/e1leod11.qub"),
    ("MOON", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/moon/e1lpod12.qub"),
    ("MOON", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/moon/e1lrod13.qub"),
    ("MOON", "GO_1102", "go-e-nims-3-tube-v1.0/go_1102/moon/e1lfo14b.qub"),
    # Moon 2 (GO_1103, Dec 1992, LONG_MAP 408-band)
    ("MOON", "GO_1103", "go-e-nims-3-tube-v1.0/go_1103/moon/e2llnmos.qut"),
    ("MOON", "GO_1103", "go-e-nims-3-tube-v1.0/go_1103/moon/e2lncal1.qut"),
]


def verify_pds_checksum(path: Path) -> dict:
    raw = path.read_bytes()
    sha256 = hashlib.sha256(raw).hexdigest()
    # Parse only the top ASCII header parameters
    head = raw[:8192].decode("ascii", errors="ignore")
    rec_bytes = int(re.search(r"RECORD_BYTES\s*=\s*(\d+)", head).group(1))
    lbl_recs = int(re.search(r"LABEL_RECORDS\s*=\s*(\d+)", head).group(1))
    file_recs = int(re.search(r"FILE_RECORDS\s*=\s*(\d+)", head).group(1))
    m_chk = re.search(r"CHECKSUM\s*=\s*(\d+)", head)
    expected_chk = int(m_chk.group(1)) if m_chk else None

    # PDS Galileo NIMS CHECKSUM = unsigned 32-bit sum of all bytes after label records
    data_bytes = raw[lbl_recs * rec_bytes :]
    import numpy as np
    computed_chk = int(np.frombuffer(data_bytes, dtype=np.uint8).sum(dtype=np.uint64) & 0xFFFFFFFF)

    return {
        "bytes": len(raw),
        "expected_bytes": file_recs * rec_bytes,
        "size_match": len(raw) == file_recs * rec_bytes,
        "sha256": sha256,
        "pds_checksum_expected": expected_chk,
        "pds_checksum_computed": computed_chk,
        "pds_checksum_match": (expected_chk == computed_chk) if expected_chk is not None else None,
    }


def main() -> None:
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("raw_pds")
    manifest_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("manifest.json")
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)

    entries = []
    for target, volume, rel_path in SELECTED_CUBES:
        url = f"{PDS_BASE}/{rel_path}"
        fname = Path(rel_path).name
        dest = out_dir / fname
        if not dest.exists():
            print(f"Downloading {fname} ({target}, {volume})...", flush=True)
            subprocess.run(["curl", "-sSLf", "-o", str(dest), url], check=True)
        info = verify_pds_checksum(dest)
        assert info["size_match"], f"Size mismatch for {fname}: {info}"
        if info["pds_checksum_expected"] is not None:
            assert info["pds_checksum_match"], f"PDS checksum mismatch for {fname}: {info}"
        entries.append(
            {
                "filename": fname,
                "target": target,
                "volume": volume,
                "url": url,
                **info,
            }
        )
        print(
            f"  OK {fname:14s} target={target:5s} bytes={info['bytes']:10d} "
            f"pds_chk={info['pds_checksum_match']} sha256={info['sha256'][:12]}...",
            flush=True,
        )

    manifest_path.write_text(json.dumps({"cubes": entries}, indent=2) + "\n")
    print(f"Wrote manifest with {len(entries)} verified cubes to {manifest_path}")


if __name__ == "__main__":
    main()
