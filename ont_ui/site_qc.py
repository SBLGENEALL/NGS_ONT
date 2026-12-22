"""Read-only, one-reference site QC for staged ONT batch results."""
from collections import Counter
from pathlib import Path
import subprocess
import tempfile

import pandas as pd

BASES = "ACGT"


def decode(ref, depth, bases, qualities):
    """Parse samtools mpileup read-bases. Count deletions at deleted coordinates."""
    counts, inserts = Counter(), Counter()
    qsum = n = i = 0
    if depth == 0 and bases == "*":
        return counts, inserts, None
    while i < len(bases):
        b = bases[i]
        i += 1
        if b == "^":
            i += 1  # read-start mapping quality
            continue
        if b == "$":
            continue
        if b in "+-":
            start = i
            while i < len(bases) and bases[i].isdigit():
                i += 1
            size = int(bases[start:i])
            if size < 1 or i + size > len(bases):
                raise ValueError("Malformed pileup indel")
            if b == "+":
                inserts[bases[i:i + size].upper()] += 1
            i += size
            continue
        if n >= len(qualities):
            raise ValueError("Missing pileup qualities")
        if b in "*#":
            counts["Del"] += 1
        elif b in "<>":
            counts["Skip"] += 1
        else:
            base = ref if b in ".,=" else b.upper()
            if base not in "ACGTRYSWKMBDHVN":
                raise ValueError("Unexpected pileup symbol")
            if base in BASES:
                counts[base] += 1
                qsum += ord(qualities[n]) - 33
            else:
                counts["N"] += 1
        n += 1
    if n != depth or len(qualities) != depth:
        raise ValueError("Pileup depth mismatch")
    total = sum(counts[b] for b in BASES)
    return counts, inserts, round(qsum / total, 2) if total else None


def site_table(lines, contig, seq):
    rows = {}
    for line in lines:
        name, pos, _, dp, bases, quals = line.rstrip("\r\n").split("\t")
        p = int(pos)
        if name != contig or not 1 <= p <= len(seq) or p in rows:
            raise ValueError("BAM and staged reference coordinates differ")
        rows[p] = decode(seq[p-1], int(dp), bases, quals)
    records = []
    for p, ref in enumerate(seq, 1):
        c, ins, mean = rows.get(p, (Counter(), Counter(), None))
        called = sum(c[b] for b in BASES)
        depth = called + c["N"]
        alt = called - c[ref] if ref in BASES else None
        rec = dict(Pos=p, Ref=ref, Depth=depth, Called=called,
                   **{b: c[b] for b in "ACGTN"}, Del=c["Del"], Ins=sum(ins.values()),
                   Skip=c["Skip"], MeanBQ=mean, NonRef=alt)
        for key in [*BASES, "NonRef"]:
            rec[key+"%"] = round(100 * rec[key] / called, 3) if called and rec[key] is not None else None
        rec["Insertions"] = " ".join(f"{s}({k})" for s,k in ins.most_common())
        records.append(rec)
    return pd.DataFrame(records)


def read_qc(bam: Path, fasta: Path):
    header, *lines = fasta.read_text(encoding="utf-8").splitlines()
    seq = "".join(lines).upper()
    if not header.startswith(">") or not seq or ">" in seq or not header[1:].strip():
        raise ValueError("Single reference FASTA required")
    # No -f: explicit bases; no faidx side effects on shared staged files.
    args = ["samtools", "mpileup", "-B", "-A", "-x", "-d", "0", "-Q", "0",
            "-q", "0", "--ff", "0xF04", str(bam)]
    with tempfile.TemporaryFile() as errors, subprocess.Popen(
            args, stdout=subprocess.PIPE, stderr=errors, text=True) as proc:
        frame = site_table(proc.stdout, header[1:].split()[0], seq)
        if proc.wait():
            errors.seek(0)
            raise RuntimeError(errors.read().decode(errors="replace")[-600:])
    return frame


def render(st, bam, fasta, details, display):
    st.markdown("#### Site QC · 염기별 read 지지 수")
    st.caption("분석에 사용한 BAM 기준 · 원본 전체 FASTQ와 다를 수 있습니다. "
               "기존 variant 판정에는 영향을 주지 않습니다.")
    if not bam.is_file() or not fasta.is_file():
        st.info("Site QC에는 sorted BAM과 분석 당시의 reference FASTA가 필요합니다.")
        return
    key = f"site:{bam}:{bam.stat().st_mtime_ns}:{fasta.stat().st_mtime_ns}"
    if st.button("선택한 sample의 Site QC 계산", key=key):
        try:
            with st.spinner("위치별 염기 수를 집계하고 있습니다."):
                st.session_state["_site_qc"] = (key, read_qc(bam, fasta))
        except (OSError, ValueError, RuntimeError) as exc:
            st.session_state.pop("_site_qc", None)
            st.error(f"Site QC 계산 실패 · {exc}")
            return
    saved, df = st.session_state.get("_site_qc", (None, None))
    if saved != key:
        return
    hits = sorted({int(d["Position"]) for d in details if str(d.get("Position","")).isdigit()
                   and 1 <= int(d["Position"]) <= len(df)})
    df["Reported"] = df.Pos.isin(hits)
    st.download_button("전체 위치 QC 다운로드 (CSV)", df.to_csv(index=False).encode("utf-8-sig"),
                       bam.name.removesuffix(".sorted.bam") + ".site_qc.csv", "text/csv", key=key+"csv")
    st.caption("Depth = A+C+G+T+N · 비율과 MeanBQ는 A/C/G/T 기준 · MeanBQ는 염기 Phred 산술평균. "
               "Del은 해당 위치 결실, Ins는 해당 위치 직후 삽입입니다. N에는 모호한 염기가 포함됩니다. "
               "주 정렬만 집계하며 duplicate 및 QC fail 제외, MAPQ/BQ 최소 0, BAQ 미적용. "
               "기존 depth 및 VCF와 필터가 달라 수치가 다를 수 있습니다.")
    if hits:
        st.markdown("**보고된 변이 위치**")
        display(df[df.Reported][["Pos","Ref","Depth","A","C","G","T","N","Del","Ins","NonRef%","MeanBQ"]])
    left, right = st.columns(2)
    chosen = left.selectbox("변이 위치로 이동", hits + ["직접 입력"], key=key+"jump")
    p = int(right.number_input("Reference 위치 (1부터 시작)", min_value=1, max_value=len(df),
                               value=chosen if isinstance(chosen, int) else 1,
                               key=key+"pos"+str(chosen)))
    row = df.iloc[p-1]
    st.markdown(f"**{p:,} · REF {row.Ref} · Depth {row.Depth:,}× · Del {row.Del} · Ins {row.Ins}**")
    if not row.Called:
        st.warning("이 위치에는 A/C/G/T 판독이 없습니다. 비율은 계산하지 않습니다.")
    display(pd.DataFrame([{"Base": b, "Reads": row[b], "Support (%)": row[b+"%"]} for b in BASES]))
    if row.Ins:
        st.text("삽입 서열(건수)  " + row.Insertions)
    window = df.iloc[max(0,p-21):p+20]
    st.caption("선택 위치 주변 ±20 bp · 위 그래프는 depth, 아래는 염기별 read 수입니다.")
    try:
        chart = window.set_index("Pos")
        st.line_chart(chart[["Depth"]], height=155, color="#475569")
        st.bar_chart(chart[["A","C","G","T","N","Del"]], height=230,
                     color=["#159665","#3974D9","#484451","#DA4545","#B7BEC9","#DE922A"], stack=True)
    except (ImportError, ModuleNotFoundError):
        st.caption("그래프 모듈을 사용할 수 없어 표로 표시합니다.")
    display(window[["Pos","Ref","Depth","A","C","G","T","N","Del","Ins","NonRef%","MeanBQ","Insertions"]])
