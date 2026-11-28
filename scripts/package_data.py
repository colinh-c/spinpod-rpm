"""Build the download from the verified research manifest using the standard library."""

import hashlib
import io
import json
import tempfile
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
RESEARCH = ROOT / "research"
DESTINATION = ROOT / "public" / "SpinPod_RPM_Data.zip"


def read_payloads():
    manifest = (RESEARCH / "manifest.json").read_bytes()
    files = json.loads(manifest)["files"]
    payloads = {"manifest.json": manifest, "README.md": (RESEARCH / "README.md").read_bytes()}
    for name, record in files.items():
        path = (RESEARCH / name).resolve()
        if path.relative_to(RESEARCH).as_posix() != name or name in payloads:
            raise ValueError(f"Invalid or duplicate research filename: {name}")
        data = path.read_bytes()
        if len(data) != record["bytes"] or hashlib.sha256(data).hexdigest() != record["sha256"]:
            raise ValueError(f"Research manifest mismatch: {name}")
        payloads[name] = data
    return {f"research/{name}": data for name, data in sorted(payloads.items())}


def build():
    files = read_payloads()
    stream = io.BytesIO()
    with ZipFile(stream, "w") as bundle:
        for name, data in files.items():
            entry = ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            bundle.writestr(entry, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(stream) as bundle:
        if bundle.namelist() != list(files) or bundle.testzip() is not None:
            raise ValueError("Data archive failed its file or CRC check")
        for name, expected in files.items():
            if bundle.read(name) != expected:
                raise ValueError(f"Archived bytes changed: {name}")
    data = stream.getvalue()
    with tempfile.NamedTemporaryFile(dir=DESTINATION.parent, delete=False) as handle:
        staging = Path(handle.name)
        handle.write(data)
    try:
        staging.replace(DESTINATION)
    finally:
        staging.unlink(missing_ok=True)
    print(f"{DESTINATION.name}: {len(files)} files, {len(data)} bytes, SHA-256 {hashlib.sha256(data).hexdigest()}")


if __name__ == "__main__":
    build()
