"""Collect final plasmid FASTAs from one ONT result directory."""
import argparse
import io
import zipfile
from pathlib import Path
from typing import Iterable


def final_consensus_zip(root: Path, names: Iterable[str]) -> tuple[bytes, list[str]]:
    """Return ZIP bytes and the names of samples without a usable final file."""
    skipped = []
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name in dict.fromkeys(names):
            if not name or name in (".", "..") or "/" in name or "\\" in name:
                skipped.append(name)
                continue
            folder = root / name
            path = folder / f"{name}.consensus.fasta"
            try:
                if folder.is_symlink() or path.is_symlink() or not path.is_file():
                    skipped.append(name)
                    continue
                content = path.read_bytes()
            except OSError:
                skipped.append(name)
                continue
            if not content.strip():
                skipped.append(name)
                continue
            archive.writestr(path.name, content)
        count = len(archive.filelist)
    return (data.getvalue() if count else b""), skipped


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_root", type=Path, help="Folder containing the sample directories")
    parser.add_argument("output", type=Path, help="New ZIP file")
    args = parser.parse_args()
    names = sorted(item.name for item in args.result_root.iterdir() if item.is_dir())
    payload, missing = final_consensus_zip(args.result_root, names)
    if missing:
        print("Skipped:", ", ".join(missing))
    if not payload:
        parser.error("No final consensus FASTA files found.")
    with args.output.open("xb") as out:
        out.write(payload)
    print(f"{len(names) - len(missing)} files saved to {args.output}")
