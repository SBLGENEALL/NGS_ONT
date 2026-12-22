from ont_ui.site_qc import decode, site_table, render
from pathlib import Path
import pandas as pd
import unittest
from unittest.mock import patch
from types import SimpleNamespace

class TestSiteQC(unittest.TestCase):
    def test_counts(self):
        c, ins, q = decode('A', 8, '^].,C+2ttg-2acT$n*>', 'IIIIIIII')
        self.assertEqual(dict(c),dict(A=2,C=1,G=1,T=1,N=1,Del=1,Skip=1))
        self.assertEqual(ins, {'TT':1})
        self.assertEqual(q,40)
    def test_indels(self):
        c, ins, q = decode('G', 3, 'a+10acgtacgtacA+1gG-2aa', '!5I')
        self.assertEqual(ins, {'ACGTACGTAC':1,'G':1})
        self.assertEqual(q,20)
    def test_zero(self):
        df=site_table(['r\t2\tN\t4\tAaaT\tIIII','r\t3\tN\t1\t*\tI','r\t4\tN\t0\t*\t*'],'r','AACGT')
        self.assertEqual(df.Depth.tolist(),[0,4,0,0,0])
        self.assertEqual(df.Del.tolist(),[0,0,1,0,0])
        self.assertEqual(df.loc[1,'NonRef%'],25)
        self.assertTrue(pd.isna(df.loc[0,'NonRef%']))
    def test_bad(self):
        with self.assertRaises(ValueError): decode('A',2,'A','III')
        with self.assertRaises(ValueError): site_table(['b\t1\tN\t1\tC\tI'],'a','T')
    def test_render(self):
        df=site_table(['r\t2\tN\t4\tAaaT\tIIII'],'r','AACGT')
        noop=lambda *a,**kw:None
        st=SimpleNamespace(markdown=noop,caption=noop,session_state={},button=lambda *a,**kw:True,
            download_button=noop,columns=lambda n:[st,st],selectbox=lambda label,hits,**kw:hits[0],
            number_input=lambda label,**kw:kw['value'],image=noop,warning=noop)
        import contextlib
        st.spinner=st.expander=lambda label:contextlib.nullcontext()
        with patch('ont_ui.site_qc.read_qc',return_value=df):
            for details in ([],[{'Position':2}]):
                render(st,Path(__file__),Path(__file__),details,noop)
                self.assertEqual(df.Reported.sum(),len(details))

    def test_real_bam(self):
        import tempfile,os,sys
        try:
            import pysam
        except ImportError:
            self.skipTest("Optional pysam fixture")
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            bam=root/'r.sorted.bam'
            fa=root/'r.fasta'
            fa.write_text('>r\nACGTA\n')
            with pysam.AlignmentFile(str(bam),'wb',header={'SQ':[{'SN':'r','LN':5}]}) as out:
                for i,(seq,cigar,flag) in enumerate([('ACGT','4M',0),('ATGT','4M',16),('ACAGT','2M1I2M',0),('ACT','2M1D1M',0),('ANGT','4M',0),('TTTT','4M',2048),('CCCC','4M',2048),('AAAA','4M',256),('AAAA','4M',512),('AAAA','4M',1024)]):
                    r=pysam.AlignedSegment()
                    r.query_name=str(0 if i==6 else i)
                    r.query_sequence=seq
                    r.flag=flag
                    r.reference_id=0
                    r.reference_start=0
                    r.mapping_quality=60
                    r.cigarstring=cigar
                    r.query_qualities=[30]*len(seq)
                    out.write(r)
            wrapper=root/'samtools'
            wrapper.write_text('#!'+sys.executable+'\nimport pysam,sys\nsys.stdout.write(pysam.samtools.mpileup(*sys.argv[2:]))\n')
            wrapper.chmod(0o700)
            from ont_ui.site_qc import read_qc
            with patch.dict(os.environ, PATH=tmp+os.pathsep+os.environ['PATH']):
                df=read_qc(bam,fa)
            self.assertEqual(df.Depth.tolist(),[6,6,5,6,0])
            self.assertEqual(df.loc[1,['C','T','N','Ins','NonRef%']].tolist(),[3,2,1,1,40])
            self.assertEqual(df.loc[2,'Del'],1)
            self.assertEqual(df.loc[1,'MeanBQ'],30)
            self.assertEqual(df.SupplementaryDepth.tolist(),[1,1,1,1,0])
            self.assertEqual(df.OverlapRemoved.tolist(),[1,1,1,1,0])
            self.assertEqual(df.PrimaryDepth.tolist(),[5,5,4,5,0])

class TestDepthOverview(unittest.TestCase):
    def test_boundaries(self):
        from ont_ui.site_qc import depth_runs, depth_svg, trace_document
        from xml.etree import ElementTree
        values=[0]*724+[1]*975+[97]*301
        self.assertEqual(depth_runs(values),[[1,724,0],[725,1699,1]])
        self.assertEqual(depth_runs([1,1,3,0]),[[1,2,1],[4,4,0]])
        df=site_table([], 'r', 'A'*2000)
        df['Depth']=df['A']=values
        df['PipelineDepth']=97
        df['Reported']=False
        paths=ElementTree.fromstring(depth_svg(df)).findall('.//{*}polyline')
        self.assertEqual([len(x.attrib['points'].split()) for x in paths],[2000,2000])
        doc=trace_document(df,'test')
        self.assertIn('[[1, 724, 0], [725, 1699, 1]]',doc)
        self.assertNotIn('__GRAPH__',doc)
        self.assertNotIn('__ROWS__',doc)
    def test_compare(self):
        import tempfile
        from ont_ui.site_qc import pipeline_depth
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'x.depth.txt'
            path.write_text('r\t1\t0\nr\t2\t99\n')
            self.assertEqual(pipeline_depth(path,'r',2),[0,99])
            for name, length in [('other',2),('r',1),('r',3)]:
                with self.assertRaises(ValueError):
                    pipeline_depth(path,name,length)

class TestSplitAlignments(unittest.TestCase):
    def test_same_id_across_origin_and_overlaps(self):
        lines = [
            "r\t1\tN\t2\tAa\tII\tx,y\t2048,2064",
            "r\t2\tN\t3\tT+1ACG\tI!I\tx,x,y\t2048,0,0",
            "r\t3\tN\t2\tA+1TG+1C\t!I\tx,x\t2048,2064",
            "r\t4\tN\t2\t*A\t!I\tx,x\t0,2048",
            "r\t5\tN\t1\tG\tI\tx\t0",
        ]
        df=site_table(lines,"r","ACGTGA",require_ids=True)
        self.assertEqual(df.Depth.tolist(),[2,2,1,0,1,0])
        self.assertEqual(df.PrimaryDepth.tolist(),[0,2,0,0,1,0])
        self.assertEqual(df.SupplementaryDepth.tolist(),[2,0,1,0,0,0])
        self.assertEqual(df.OverlapRemoved.tolist(),[0,1,1,1,0,0])
        self.assertEqual(df.loc[1,"Ins"],0)
        self.assertEqual(df.loc[1,"C"],1)
        self.assertEqual(df.loc[2,"Insertions"],"C(1)")
        self.assertEqual(df.loc[3,"Del"],1)
    def test_missing_names(self):
        for line in ["r\t1\tN\t1\tA\tI", "r\t1\tN\t1\tA\tI\t*\t2048"]:
            with self.assertRaises(ValueError):
                site_table([line],"r","A",require_ids=True)

class TestInlineViewer(unittest.TestCase):
    def test_auto_open_compare_and_hide_again(self):
        import contextlib, tempfile
        from types import SimpleNamespace
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bam, fa = root/"s.sorted.bam", root/"s.fasta"
            bam.touch()
            fa.write_text(">s\nAC\n")
            (root/"s.depth.txt").write_text("s\t1\t4\ns\t2\t5\n")
            files = {}
            def download(label, data, name, *args, **kwargs):
                files[name] = data.decode()
            def noop(*args, **kwargs):
                pass
            st = SimpleNamespace(session_state={}, markdown=noop, caption=noop,
                spinner=lambda label: contextlib.nullcontext(),
                expander=lambda label: contextlib.nullcontext(),
                download_button=download, image=noop, warning=noop,
                number_input=lambda label, **kw: kw['value'])
            df=site_table([], "s", "AC")
            with patch("ont_ui.site_qc.read_qc",return_value=df) as read:
                for switch in [False, True, False]:
                    def checkbox(label, **kw):
                        self.assertFalse(kw["value"])
                        return switch
                    st.checkbox=checkbox
                    render(st,bam,fa,[],noop)
                    self.assertEqual(files["s.depth.svg"].count("<polyline"),1+int(switch))
                    self.assertEqual("PipelineDepth" in files["s.site_qc.csv"],switch)
                    self.assertEqual("Pipeline (incl." in files["s.site_qc.html"],switch)
                self.assertEqual(read.call_count,1)
