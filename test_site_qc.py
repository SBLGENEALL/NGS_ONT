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
            number_input=lambda label,**kw:kw['value'],line_chart=noop,bar_chart=noop,warning=noop)
        import contextlib
        st.spinner=lambda label:contextlib.nullcontext()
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
                for i,(seq,cigar,flag) in enumerate([('ACGT','4M',0),('ATGT','4M',16),('ACAGT','2M1I2M',0),('ACT','2M1D1M',0),('ANGT','4M',0),('TTTT','4M',2048)]):
                    r=pysam.AlignedSegment()
                    r.query_name=str(i)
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
            self.assertEqual(df.Depth.tolist(),[5,5,4,5,0])
            self.assertEqual(df.loc[1,['C','T','N','Ins','NonRef%']].tolist(),[3,1,1,1,25])
            self.assertEqual(df.loc[2,'Del'],1)
            self.assertEqual(df.loc[1,'MeanBQ'],30)
