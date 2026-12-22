import tempfile
import unittest
from pathlib import Path
from ont_ui.batch import (BatchPreparationError, BatchSettings, ServerPathUpload,
    parse_uploaded_reference, prepare_batch_job, server_reference_uploads)


def packet(tag, payload):
    return bytes([tag]) + len(payload).to_bytes(4, "big") + payload


class TestSnapGeneReference(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.refs = self.root / "refs"
        self.refs.mkdir()
        self.path = self.refs / "01. Test.DNA"
        self.data = (packet(9, b"SnapGene" + bytes.fromhex("0001 000e 0010"))
                     + packet(0, bytes([3]) + b"acgtN"*20) + packet(16, b"\xff\x80"))
        self.path.write_bytes(self.data)

    def test_mixed(self):
        (self.refs/"._01.dna").write_bytes(b"x")
        nested = self.refs / "sub"
        nested.mkdir()
        (nested/"two.fa").write_text(">two\nACGT\n")
        items = server_reference_uploads(str(self.refs))
        self.assertEqual([parse_uploaded_reference(i).sequence for i in items], ["ACGTN"*20,"ACGT"])

    def test_invalid(self):
        for data in [self.data[:-1], b"bad", self.data + packet(0, b"\x01ACGT")]:
            self.path.write_bytes(data)
            with self.assertRaises(BatchPreparationError):
                parse_uploaded_reference(ServerPathUpload(self.path))

    def test_staging(self):
        reads = self.root / "sample.fastq"
        reads.write_text("@x\nACGT\n+\nIIII\n")
        job = prepare_batch_job(self.root, [ServerPathUpload(self.path)], [],
            [{"reference": self.path.name, "samples":[{"name":"s", "files":[ServerPathUpload(reads)]}]}],
            BatchSettings("check"))
        staged, = (job.job_dir / "staged/references/check").glob("*.fasta")
        self.assertEqual("".join(staged.read_text().splitlines()[1:]),"ACGTN"*20)
        self.assertEqual(self.path.read_bytes(), self.data)
