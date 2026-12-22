import builtins
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from ont_ui.batch import BatchSettings, ServerPathUpload, prepare_batch_job
from ont_ui.audit import append_usage_event


_real_import = builtins.__import__


def _import_ui(name, *args, **kwargs):
    if name == "streamlit":
        return MagicMock()
    return _real_import(name, *args, **kwargs)


with patch("builtins.__import__", _import_ui):
    import app as ui

class AnalysisHistoryTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.log = self.root/"usage.csv"
        self.runs = self.root/"ui_runs"
        self.runs.mkdir()
        self.ui = MagicMock()
        self.ui.session_state = {}
        for key, value in [('UI_RUN_ROOT',self.runs), ('USAGE_LOG_PATH',self.log), ('st',self.ui)]:
            ctx = patch.object(ui, key, value)
            ctx.start()
            self.addCleanup(ctx.stop)

    def create(self, experiment="trial"):
        ref, reads = self.root/"ref.fa", self.root/"seq.fastq"
        ref.write_text(">s\nACGT\n")
        reads.write_text("@r\nACGT\n+\nIIII\n")
        job = prepare_batch_job(self.runs,[ServerPathUpload(ref)],[],
            [dict(reference="ref.fa",samples=[dict(name="sample1",files=[ServerPathUpload(reads)])])],
            BatchSettings(experiment))
        ref_file, = (job.job_dir/"staged"/"references"/experiment).glob("*.fasta")
        s = ref_file.stem
        out = job.job_dir/"results"/(experiment+"_time")/s
        out.mkdir(parents=True)
        (out/(s+".flagstat.txt")).write_text("10 + 0 in total\n10 + 0 mapped (100.00% : N/A)\n")
        (out/(s+".depth.txt")).write_text("".join(f"{s}\t{i}\t12\n" for i in range(1,5)))
        return job

    def log_job(self, job, timestamp):
        with patch("ont_ui.audit.usage_timestamp",return_value=timestamp):
            append_usage_event(self.log,event="COMPLETED",project_name="검증 실험",user_name="Test Analyst",
                               reference_count=1,analysis_count=1,job_id=job.job_dir.name)

    def test_sort_and_restore(self):
        a,b=self.create(),self.create()
        self.log_job(a,"2026-01-01T10:00:00+09:00")
        self.log_job(b,"2026-01-02T10:00:00+09:00")
        rows, warnings = ui._history_entries(self.runs,self.log)
        self.assertEqual(warnings,[])
        self.assertEqual([r['job'] for r in rows],[b,a])
        result=ui._history_result(rows[0])
        self.assertEqual(result['audit']['user_name'],"Test Analyst")
        self.assertEqual(result['audit']['project_name'],"검증 실험")
        self.assertEqual(result['samples'][0]['mean_depth'],12)
        self.assertEqual(result['samples'][0]['coverage_10x'],1)

    def test_no_log_and_invalid(self):
        job=self.create()
        (self.runs/"link").symlink_to(job.job_dir)
        bad=self.runs/"broken"
        bad.mkdir()
        (bad/"batch_manifest.json").write_text("{")
        rows,warnings=ui._history_entries(self.runs,self.log)
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0]['analyst'],'—')
        self.assertEqual(rows[0]['project'],'trial')
        self.assertTrue(warnings)

    def test_open_and_back(self):
        job=self.create()
        self.ui.session_state['batch_result']='current'
        ui._open_history_page()
        self.ui.columns.side_effect=lambda widths: [self.ui for _ in widths]
        self.ui.text_input.return_value='trial'
        self.ui.button.side_effect=lambda name,**kw: name=='열기'
        ui._history_page()
        self.assertEqual(self.ui.session_state['history_detail']['job'],job)
        with patch.object(ui,'_render_batch_results') as render:
            ui._history_page()
            render.assert_called_once()
        self.ui.button.side_effect=lambda name,**kw:name=='← 목록으로'
        ui._history_page()
        self.assertNotIn('history_detail',self.ui.session_state)
        ui._close_settings_page()
        self.assertFalse(self.ui.session_state['show_history'])
        self.assertEqual(self.ui.session_state['batch_result'],'current')
