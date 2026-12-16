import io
import tempfile
import unittest
import zipfile
from pathlib import Path

from ont_ui.consensus_zip import final_consensus_zip


class FinalConsensusTests(unittest.TestCase):
    def test_batch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            names = [f"sample{i}" for i in range(45)]
            for name in names + ["other"]:
                folder = root / name
                folder.mkdir()
                (folder / f"{name}.consensus.fasta").write_bytes(b">final\nACGT\n")
                (folder / f"{name}.samtools.consensus.fasta").write_bytes(b">raw\nAAAA\n")
                (folder / f"{name}.bam").write_bytes(b"BAM")
            payload, skipped = final_consensus_zip(root, names + names[:1])
            self.assertEqual(skipped, [])
            with zipfile.ZipFile(io.BytesIO(payload)) as archive:
                self.assertEqual(archive.namelist(), [f"{n}.consensus.fasta" for n in names])
                self.assertTrue(all(archive.read(n) == b">final\nACGT\n" for n in archive.namelist()))

    def test_missing_empty_and_symlinks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "a").mkdir()
            (root / "a/a.consensus.fasta").touch()
            (root / "b").mkdir()
            (root / "b/b.consensus.fasta").symlink_to(root / "a/a.consensus.fasta")
            (root / "c").symlink_to(root / "a", target_is_directory=True)
            names = ["a", "b", "c", "../unsafe", "missing"]
            self.assertEqual(final_consensus_zip(root, names), (b"", names))
            (root / "a/a.consensus.fasta").write_bytes(b">a\nAC\n")
            data, skipped = final_consensus_zip(root, names)
            self.assertTrue(data)
            self.assertEqual(skipped, names[1:])
