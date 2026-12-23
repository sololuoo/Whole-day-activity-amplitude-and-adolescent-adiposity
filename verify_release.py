"""Check the published inventory and the frozen inputs. Uses only the standard library."""
from pathlib import Path
import hashlib
import json


def verify(root):
    root = Path(root).resolve()
    manifest = json.loads((root / "MANIFEST.json").read_bytes())
    entries = manifest["files"]
    files = {row["path"]: row for row in entries}
    if not files or len(files) != len(entries):
        raise ValueError("Empty or duplicate file inventory")
    frozen = json.loads((root / "aggregate/frozen_manifest.json").read_bytes())
    errors = []
    for name, row in files.items():
        path = (root / name).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            errors.append(name)
            continue
        data = path.read_bytes()
        if len(data) != row["bytes"] or hashlib.sha256(data).hexdigest() != row["sha256"]:
            errors.append(name)
    for item in frozen:
        name = "aggregate/" + item["file"]
        if files.get(name, {}).get("sha256") != item["sha256"]:
            errors.append("frozen input " + name)
    if errors:
        raise SystemExit("Missing or modified files:\n" + "\n".join(errors))
    print(f"Verified {len(files)} files, including {len(frozen)} frozen inputs.")


if __name__ == "__main__":
    verify(Path(__file__).parent)
