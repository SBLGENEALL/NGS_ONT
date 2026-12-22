"""Read-only, one-reference site QC for staged ONT batch results."""
from collections import Counter
from pathlib import Path
import subprocess
import tempfile

import pandas as pd

BASES = "ACGT"


def decode(ref, depth, bases, qualities, names=None, flags=None):
    """One observation per ONT read ID at this locus, even across split alignments."""
    counts, inserts = Counter(), Counter()
    if depth == 0 and bases == "*":
        return counts, inserts, None
    if len(qualities) != depth:
        raise ValueError("Pileup depth mismatch")
    if names is not None and (len(names) != depth or flags is None or len(flags) != depth
                              or any(not q or q == "*" for q in names)):
        raise ValueError("Cannot identify unique ONT reads from pileup QNAME / FLAG")
    best = {}
    n = i = 0
    while i < len(bases):
        b = bases[i]
        i += 1
        if b == "^":
            i += 1  # read-start mapping quality
            continue
        if b == "$":
            continue
        if n >= depth:
            raise ValueError("Missing pileup qualities")
        if b in "*#":
            base = "Del"
        elif b in "<>":
            base = "Skip"
        else:
            base = ref if b in ".,=" else b.upper()
            if base not in "ACGTRYSWKMBDHVN":
                raise ValueError("Unexpected pileup symbol")
            if base not in BASES:
                base = "N"
        # Keep indel annotations attached to the winning observation.
        insert = ""
        while i < len(bases) and bases[i] in "+-":
            sign = bases[i]
            i += 1
            start = i
            while i < len(bases) and bases[i].isdigit():
                i += 1
            size = int(bases[start:i])
            if size < 1 or i + size > len(bases):
                raise ValueError("Malformed pileup indel")
            if sign == "+":
                insert += bases[i:i + size].upper()
            i += size
        read = names[n] if names is not None else n
        supp = bool(flags[n] & 0x800) if flags is not None else False
        q = ord(qualities[n]) - 33
        # Ignore skips when a real alignment is present. Ties keep BAM order.
        rank = (base != "Skip", not supp, q)
        if read not in best or rank > best[read][0]:
            best[read] = (rank, base, insert)
        n += 1
    if n != depth:
        raise ValueError("Pileup depth mismatch")
    qsum = 0
    if depth > len(best):
        counts["OverlapRemoved"] = depth - len(best)
    for (_, primary, q), base, insert in best.values():
        counts[base] += 1
        if base in BASES:
            qsum += q
        if not primary and base in "ACGTN":
            counts["SupplementaryDepth"] += 1
        if insert:
            inserts[insert] += 1
    total = sum(counts[b] for b in BASES)
    return counts, inserts, round(qsum / total, 2) if total else None


def site_table(lines, contig, seq, require_ids=False):
    rows = {}
    for line in lines:
        name, pos, _, dp, bases, quals, *extra = line.rstrip("\r\n").split("\t")
        p = int(pos)
        if name != contig or not 1 <= p <= len(seq) or p in rows:
            raise ValueError("BAM and staged reference coordinates differ")
        if (extra or require_ids) and len(extra) != 2:
            raise ValueError("samtools mpileup --output-extra QNAME,FLAG is required")
        names = extra[0].split(",") if extra else None
        flags = [int(v) for v in extra[1].split(",")] if extra and int(dp) else None
        rows[p] = decode(seq[p-1], int(dp), bases, quals, names, flags)
    records = []
    for p, ref in enumerate(seq, 1):
        c, ins, mean = rows.get(p, (Counter(), Counter(), None))
        called = sum(c[b] for b in BASES)
        depth = called + c["N"]
        alt = called - c[ref] if ref in BASES else None
        rec = dict(Pos=p, Ref=ref, Depth=depth, Called=called,
                   PrimaryDepth=depth-c["SupplementaryDepth"],
                   SupplementaryDepth=c["SupplementaryDepth"],
                   OverlapRemoved=c["OverlapRemoved"],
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
            "-q", "0", "--ff", "0x704", "--output-extra", "QNAME,FLAG", str(bam)]
    with tempfile.TemporaryFile() as errors, subprocess.Popen(
            args, stdout=subprocess.PIPE, stderr=errors, text=True) as proc:
        frame = site_table(proc.stdout, header[1:].split()[0], seq, require_ids=True)
        if proc.wait():
            errors.seek(0)
            raise RuntimeError(errors.read().decode(errors="replace")[-600:])
    return frame


def pipeline_depth(path, contig, length):
    """Only compare complete, consecutive coordinates from this reference."""
    values = []
    with path.open(encoding="utf-8") as lines:
        for line in lines:
            key, pos, count = line.rstrip().split("\t")
            value = int(count)
            if key != contig or int(pos) != len(values)+1 or value < 0 or len(values) >= length:
                raise ValueError("depth 좌표 또는 reference 불일치")
            values.append(value)
    if len(values) != length:
        raise ValueError("depth 파일 길이 불일치")
    return values


def depth_runs(values):
    """Return inclusive 1-based intervals of exactly zero or one read."""
    runs = []
    for pos, value in enumerate(values, 1):
        if value not in (0, 1):
            continue
        if runs and runs[-1][1] == pos-1 and runs[-1][2] == value:
            runs[-1][1] = pos
        else:
            runs.append([pos, pos, value])
    return runs


def depth_svg(df):
    """Draw all positions, including zeros, without binning or smoothing."""
    site = df.Depth.tolist()
    original = df.PipelineDepth.tolist() if "PipelineDepth" in df else []
    length = len(site)
    high = max(1, max(site), max(original, default=0))
    def x(i):
        return 70 + 900*i/max(1, length-1)
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="220" viewBox="0 0 1000 220">',
           '<rect width="1000" height="220" fill="white"/>',
           '<g font-family="sans-serif" font-size="14" fill="#42546c">',
           '<text x="70" y="19" fill="#185abc">Site QC</text>']
    if original:
        out.append('<text x="155" y="19" fill="#af5100">Pipeline (incl. supplementary)</text>')
    for tick in sorted({round(high*k/4) for k in range(5)}):
        y = 170 - tick/high*135
        out.append(f'<path d="M70 {y}H970" stroke="#e0e6ee"/><text x="60" y="{y+5}" text-anchor="end">{tick}×</text>')
    for i in sorted({round((length-1)*k/6) for k in range(7)}):
        out.append(f'<text x="{x(i)}" y="208" text-anchor="middle">{i+1:,}</text>')
    for values, color, width in [(original, "#d77914", 3.3), (site, "#185abc", 1.7)]:
        if not values:
            continue
        points = " ".join(f"{x(i):.3f},{170-135*v/high:.3f}" for i,v in enumerate(values))
        out.append(f'<polyline points="{points}" stroke="{color}" stroke-width="{width}" stroke-linecap="round" fill="none"/>')
        if length == 1:
            out.append(f'<circle cx="70" cy="{170-135*values[0]/high}" r="3" fill="{color}"/>')
    for a,b,v in depth_runs(site):
        color = "#be264b" if v == 0 else "#e7aa23"
        out.append(f'<rect x="{x(a-1)}" y="178" width="{max(1,x(b-1)-x(a-1))}" height="7" fill="{color}"/>')
    out.append('</g></svg>')
    return "".join(out)


def render(st, bam, fasta, details, display, cache_key="_site_qc"):
    st.markdown("#### Interactive viewer")
    if not bam.is_file() or not fasta.is_file():
        st.info("Site QC에는 sorted BAM과 분석 당시의 reference FASTA가 필요합니다.")
        return
    depth_file = bam.with_name(bam.name.removesuffix(".sorted.bam") + ".depth.txt")
    key = f"site_unique_v4:{bam}:{bam.stat().st_mtime_ns}:{fasta.stat().st_mtime_ns}"
    if st.session_state.get(cache_key, (None, None))[0] != key:
        try:
            with st.spinner("위치별 염기 수를 집계하고 있습니다."):
                st.session_state[cache_key] = (key, read_qc(bam, fasta))
        except (OSError, ValueError, RuntimeError) as exc:
            st.session_state.pop(cache_key, None)
            st.error(f"Site QC 계산 실패 · {exc}")
            return
    saved, df = st.session_state.get(cache_key, (None, None))
    if saved != key:
        return
    compare = depth_file.is_file() and st.checkbox(
        "Pipeline depth 비교", value=False, key=key+"compare",
        help="기존 depth.txt의 정렬 수를 겹쳐 표시합니다. 동일 리드의 중복 정렬 때문에 차이가 날 수 있습니다.",
    )
    if compare and "PipelineDepth" not in df:
        try:
            with fasta.open(encoding="utf-8") as handle:
                contig = handle.readline().strip()[1:].split()[0]
            df["PipelineDepth"] = pipeline_depth(depth_file, contig, len(df))
        except (ValueError, IndexError, OSError) as exc:
            st.warning(f"기존 depth를 비교할 수 없습니다 · {exc}")
    hits = sorted({int(d["Position"]) for d in details if str(d.get("Position","")).isdigit()
                   and 1 <= int(d["Position"]) <= len(df)})
    df["Reported"] = df.Pos.isin(hits)
    name = bam.name.removesuffix(".sorted.bam")
    view = df.drop(columns=["PipelineDepth"]) if not compare and "PipelineDepth" in df else df
    graph = depth_svg(view)
    doc = trace_document(view, name, graph)
    st.caption("위치별 read ID를 한 번씩 집계합니다. 클릭으로 위치 이동 · 피크 드래그로 구간 선택 · Ctrl+F로 서열 검색")
    if compare and "PipelineDepth" in df:
        st.caption("파랑은 Site QC, 주황은 기존 Pipeline depth입니다. Pipeline은 겹치는 정렬을 중복 집계할 수 있습니다.")
    try:
        from streamlit.components.v1 import html as embed_html
        embed_html(doc, height=1130, scrolling=True)
    except Exception as exc:
        st.warning(f"인터랙티브 그래프를 표시하지 못했습니다. {exc}")
        st.image(graph, use_container_width=True)
    with st.expander("집계 기준"):
        st.caption("Depth = A+C+G+T+N · 비율과 MeanBQ는 A/C/G/T 기준입니다. "
                   "Del은 해당 위치 결실, Ins는 직후 삽입입니다. N은 모호한 염기를 포함합니다. "
                   "Primary와 Supplementary가 겹치면 Primary를 우선합니다. "
                   "같은 유형에서는 높은 BQ 우선, Secondary·duplicate·QC fail 제외, MAPQ/BQ 최소 0, BAQ 미적용. "
                   "분석에 사용한 BAM 기준으로, 전체 FASTQ 및 VCF와 수치가 다를 수 있습니다.")
    st.download_button("Interactive viewer 저장 (HTML)", doc.encode("utf-8"),
                       name + ".site_qc.html", "text/html", key=key+"html", on_click="ignore")
    st.download_button("전체 Depth 그래프 저장 (SVG)", graph.encode(), name + ".depth.svg",
                       "image/svg+xml", key=key+"depth", on_click="ignore")
    st.download_button("전체 위치 QC 다운로드 (CSV)", view.to_csv(index=False).encode("utf-8-sig"),
                       name + ".site_qc.csv", "text/csv", key=key+"csv", on_click="ignore")


def trace_document(df, name, graph=None):
    """Offline viewer. Each curve is an illustration of discrete support, not raw signal."""
    import html
    cols = ["Ref","A","C","G","T","N","Del","Ins","MeanBQ","Insertions","Reported"]
    cols += ["PipelineDepth", "PrimaryDepth", "SupplementaryDepth", "OverlapRemoved"]
    data = df.reindex(columns=cols).to_json(orient="values").replace("<", r"\u003c")
    import json
    return (_TRACE.replace("__ROWS__", data)
            .replace("__RUNS__", json.dumps(depth_runs(df.Depth.tolist())))
            .replace("__GRAPH__", graph or depth_svg(df))
            .replace("__NAME__", html.escape(name)))


_TRACE = r"""<!doctype html><html lang="ko"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Interactive viewer · __NAME__</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#203049;background:#fff;font:13px system-ui,sans-serif}
main{max-width:1520px;margin:auto;border:1px solid #d6dee9;border-radius:12px;overflow:hidden}
header,nav,footer,#summary,#counts{display:flex;align-items:center;gap:8px;flex-wrap:wrap}
header,nav,footer{padding:10px 14px}header{background:#f2f6fb}strong{font-size:15px}
small{color:#52667e;font-size:12px}header small{overflow:hidden;text-overflow:ellipsis;white-space:nowrap;flex:1}
button,input,select{background:white;border:1px solid #cdd8e5;color:#203049;font:inherit;border-radius:6px;padding:5px 8px}
button,select{cursor:pointer}button:hover{background:#eef3ff}button:disabled{opacity:.4;cursor:default}
input[type=number]{width:90px}input[type=range]{width:100%;margin:0;padding:0;accent-color:#315ace;cursor:pointer}
form,section{display:flex;align-items:center;gap:4px}section:last-child{margin-left:auto}
#plot{display:block;width:100%;height:272px;cursor:crosshair;touch-action:pan-y}
#scroll{padding:0 16px 8px 80px}article{border-top:1px solid #e2e8ef;padding:10px 14px;background:#fafbfd}
#counts{margin-top:8px;font-variant-numeric:tabular-nums}#counts span{padding:4px 9px;border:1px solid #dfe5ee;border-radius:5px;background:white}
#ins{max-height:44px;overflow:auto;word-break:break-all}footer{font-size:12px;color:#50647c}
#find{padding:10px 14px 6px;border-bottom:1px solid #e1e7ee;display:flex;gap:7px;align-items:center;flex-wrap:wrap}
#query{min-width:145px;flex:1;font:14px monospace;letter-spacing:1px}
#query:focus{outline:2px solid #2764dc}#find label{white-space:nowrap}
#matchInfo{color:#204db4;font-weight:600;font-size:12px}
#find div{width:100%;display:flex;gap:6px 14px;flex-wrap:wrap;align-items:center}
#overview{position:relative;cursor:crosshair;touch-action:pan-y}
#overview svg{width:100%;height:auto;display:block}
#depthCursor{position:absolute;top:13%;bottom:15%;width:1px;background:#102a46;pointer-events:none}
#depthReadout{font-weight:600;color:#224373;font-variant-numeric:tabular-nums}
.depthHead{display:flex;gap:10px;align-items:center;flex-wrap:wrap;padding:6px 14px;border-top:1px solid #e0e6ee}
#gaps{max-width:100%;margin-left:auto}
#copyPanel{padding:10px 14px;background:#eef5fc;border-top:1px solid #d7e3ef}
#copyPanel div,#region{display:flex;gap:7px;align-items:center;flex-wrap:wrap}
#copyPanel div{margin-top:6px}
#dna{min-width:140px;flex:1;user-select:text;font:15px monospace;letter-spacing:1px}
#copyDNA{background:#2157be;border-color:#2157be;color:white;font-weight:600}
#notice{color:#174997;font-weight:600}
#bp{font-variant-numeric:tabular-nums}
#plot{user-select:none}
</style>
<main><header><strong>Interactive viewer</strong><small>__NAME__</small><b id="size"></b></header>
<div id="find" role="search">
<select id="target" aria-label="검색 대상"><option value="ref">Reference</option><option value="major">Major</option></select>
<input id="query" type="search" placeholder="서열 검색  Ctrl+F" aria-label="서열 검색" autocomplete="off" spellcheck="false">
<button id="backMatch" disabled title="Shift+Enter">이전</button><button id="nextMatch" disabled title="Enter">다음</button>
<button id="clearFind" title="검색 지우기">×</button>
<div><label><input id="both" type="checkbox"> 역상보 포함</label><label><input id="wrap" type="checkbox"> 원형 검색</label>
<output id="matchInfo" aria-live="polite">Ctrl+F · Enter 다음 · Shift+Enter 이전</output></div>
</div>
<nav><form id="jump"><label for="pos">위치</label><input id="pos" type="number" min="1" required><button>이동</button></form>
<section><button id="prev" title="이전 변이">‹</button><select id="variants" aria-label="보고된 변이"></select><button id="next" title="다음 변이">›</button></section>
<section><button id="left" title="왼쪽으로 이동">←</button><button id="right" title="오른쪽으로 이동">→</button>
<button id="out" title="축소">−</button><button id="plus" title="확대">＋</button></section></nav>
<div class="depthHead"><strong>Full-length depth</strong><output id="depthReadout"></output><select id="gaps" aria-label="낮은 depth 구간으로 이동"></select></div>
<div id="overview">__GRAPH__<span id="depthCursor"></span></div>
<div class="depthHead"><small>1 bp ~ 전체 길이 · 클릭하면 아래 피크로 이동 · Site QC 하단 띠</small><b style="color:#be264b">0×</b><b style="color:#996300">1×</b><small>Site QC는 위치별 read ID 중복을 제거합니다. 1× 피크는 단일 판독입니다.</small></div>
<canvas tabindex="0" id="plot" aria-label="염기별 지지율과 depth. 좌우 방향키로 한 칸 이동"></canvas>
<div id="scroll"><input type="range" min="1" id="slider" aria-label="전체 서열 탐색"></div>
<article><div id="summary"></div><div id="counts"></div><div id="ins"></div></article>
<div id="copyPanel">
<form id="region">
<strong>Copy sequence</strong>
<select id="copySource" aria-label="복사할 서열"><option value="ref">Reference</option><option value="major">Major</option></select>
<label>시작 <input id="first" type="number" required min="1"></label>
<label>끝 <input id="lastBase" type="number" required min="1"></label>
<button>범위 적용</button>
<select id="flank" aria-label="주변 서열 길이"><option value="10">±10 bp</option><option value="20" selected>±20 bp</option><option value="50">±50 bp</option><option value="100">±100 bp</option></select>
<button id="resetRegion" type="button">선택 위치 주변</button>
</form>
<div><input id="dna" aria-label="복사용 서열" readonly spellcheck="false"><b id="bp"></b><button id="copyDNA">서열 복사</button></div>
<div><small id="sourceHint"></small><output id="notice" aria-live="polite"></output></div>
<small>피크를 드래그하면 해당 구간만 선택됩니다. 서열 칸 클릭 후 Ctrl+C로도 복사할 수 있습니다.</small>
</div>
<footer>서열 검색은 문자 그대로 일치합니다(N 포함). Major는 삽입을 제외한 위치별 최다 염기입니다. · 피크 클릭으로 위치 선택 · ← → 한 염기 이동 · 피크는 ONT 염기별 지지율을 그린 모식도입니다. 실제 Sanger 신호가 아닙니다. · Major = 최다 관측 염기 · ◆ 보고된 변이</footer></main>
<script>
const rows=__ROWS__, n=rows.length, el=id=>document.getElementById(id);
const bases='ACGT', colors=['#009446','#215cdd','#171d27','#dc303b'];
const cv=el('plot'),ctx=cv.getContext('2d'),slider=el('slider'),pos=el('pos'),variants=el('variants');
const hits=[],total=r=>r[1]+r[2]+r[3]+r[4],depth=r=>total(r)+r[5];
function major(r){
 const a=r.slice(1,5),m=Math.max(...a);
 return m && a.indexOf(m)===a.lastIndexOf(m)?bases[a.indexOf(m)]:'–';
}
rows.forEach((r,i)=>{if(r[10])hits.push(i)});
variants.add(new Option('보고된 변이 '+hits.length+'개',''));
hits.forEach(i=>variants.add(new Option('위치 '+(i+1),i)));
variants.disabled=el('next').disabled=el('prev').disabled=!hits.length;
el('size').textContent=n.toLocaleString()+' bp';slider.max=pos.max=n;
let p=hits[0]??0, spacing=24,start,end,step,origin;
const target=el('target'), query=el('query'), message=el('matchInfo');
const sequences={ref:rows.map(r=>r[0]).join(''),major:rows.map(major).join('')};
const source=el('copySource'), dna=el('dna'), notice=el('notice');
const first=el('first'),lastBase=el('lastBase'), flank=el('flank');
first.max=lastBase.max=n;
let regionStart=0,regionEnd=0,drag=null,revision=0;
function refreshCopy(){
 revision++;el("copyDNA").disabled=false;
 const seq=sequences[source.value];
 const raw=regionStart<=regionEnd?seq.slice(regionStart,regionEnd+1):
   seq.slice(regionStart)+seq.slice(0,regionEnd+1);
 dna.value=raw.replace(/–/g,'N');
 dna.scrollLeft=0;
 first.value=regionStart+1;lastBase.value=regionEnd+1;
 el('bp').textContent=(regionStart>regionEnd?'↻ ':'')+raw.length.toLocaleString()+' bp';
 el('sourceHint').textContent=source.value==='ref'?
   'SnapGene 원본 검색용 · Reference 정방향':
   'Major · 판독 없음 또는 동률은 N, 삽입 미포함. 최종 consensus와 다를 수 있습니다.';
 notice.textContent='';
}
function setRange(a,b){
 regionStart=a;regionEnd=b;refreshCopy();
}
function around(){
 const radius=Number(flank.value);
 setRange(Math.max(0,p-radius),Math.min(n-1,p+radius));
}
source.onchange=refreshCopy;
flank.onchange=el('resetRegion').onclick=()=>{around();draw()};
el('region').onsubmit=e=>{
 e.preventDefault();
 const a=Number(first.value)-1,b=Number(lastBase.value)-1;
 if(a>b&&!el('wrap').checked){
   notice.textContent='시작이 끝보다 크면 원형 검색을 켜세요.';return;
 }
 pick(a,[a,b]);
};
for(const field of [first,lastBase])field.oninput=()=>{
 notice.textContent='범위 적용을 누르세요.';el('copyDNA').disabled=true;
};
function selectDNA(){
 dna.focus({preventScroll:true});dna.select();dna.setSelectionRange(0,dna.value.length);
}
dna.onclick=selectDNA;
async function copyDNA(){
 if(el('copyDNA').disabled)return;
 const version=revision, value=dna.value;
 selectDNA();
 try{
   if(!navigator.clipboard?.writeText)throw Error();
   await navigator.clipboard.writeText(value);
 }catch{
   if(version!==revision)return;
   selectDNA();
   let ok=false;
   try{ok=document.execCommand('copy')}catch{}
   if(!ok){notice.textContent='선택된 서열을 Ctrl+C 또는 ⌘C로 복사하세요.';return}
 }
 if(version===revision)notice.textContent=value.length.toLocaleString()+' bp 복사 완료';
}
el('copyDNA').onclick=copyDNA;
let found=[], active=-1, span=0;
function scan(seq,q,both,circular){
 const matches=[];
 if(!q.length||q.length>seq.length)return matches;
 const hay=circular?seq+seq.slice(0,q.length-1):seq;
 const letters='ACGTRYSWKMBDHVN', pair='TGCAYRSWMKVHDBN';
 const rev=both?Array.from(q,b=>pair[letters.indexOf(b)]).reverse().join(''):'';
 function collect(word,strand){
   for(let i=hay.indexOf(word);i!==-1;i=hay.indexOf(word,i+1))matches.push({i,strand});
 }
 collect(q,rev===q?'±':'+');
 if(rev&&rev!==q)collect(rev,'−');
 return matches.sort((a,b)=>a.i-b.i);
}
function visit(k){
 if(!found.length)return;
 active=(k+found.length)%found.length;
 const {i,strand}=found[active], last=i+span;
 message.textContent=(active+1)+' / '+found.length+'   ·   '+(i+1)+(last>n?' ↻ ':'–')+((last-1)%n+1)+' bp   ·   '+strand;
 pick(i,[i,(last-1)%n]);
}
function search(){
 const q=query.value.toUpperCase().replace(/\s+/g,'');
 found=[];active=-1;span=q.length;
 if(!q) message.textContent='Ctrl+F · Enter 다음 · Shift+Enter 이전';
 else if(/[^ACGTRYSWKMBDHVN]/.test(q))message.textContent='DNA 서열만 입력하세요';
 else{
   found=scan(sequences[target.value],q,el('both').checked,el('wrap').checked);
   if(found.length)visit(0);
   else message.textContent='일치하는 서열 없음';
 }
 el('backMatch').disabled=el('nextMatch').disabled=found.length<2;
 if(!found.length)draw();
}
query.oninput=search;
for(const control of [target,el('both'),el('wrap')])control.onchange=search;
el('backMatch').onclick=()=>visit(active-1);
el('nextMatch').onclick=()=>visit(active+1);
el('clearFind').onclick=()=>{query.value='';search();query.focus()};
document.addEventListener('keydown',e=>{
 if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='f'){
   e.preventDefault();query.focus();query.select();
 }else if(e.target===query&&!e.isComposing){
   if(e.key==='Enter'){e.preventDefault();visit(active+(e.shiftKey?-1:1))}
   if(e.key==='Escape'){e.preventDefault();query.value='';search();cv.focus()}
 }
});
const overview=el('overview'), readout=el('depthReadout'), gaps=el('gaps');
const intervals=__RUNS__;
gaps.add(new Option('0× / 1× 구간 이동 ('+intervals.length+')',''));
intervals.forEach(([a,b,v])=>gaps.add(new Option(a+'–'+b+' bp · '+v+'×',a-1)));
gaps.disabled=!intervals.length;
gaps.onchange=()=>{
 if(gaps.value==='')return;
 const [a,b]=intervals.find(r=>r[0]===Number(gaps.value)+1);
 pick(a-1,[a-1,b-1]);gaps.value='';
};
function showDepth(i){
 const r=rows[i];
 readout.textContent=(i+1).toLocaleString()+' bp   ·   Site QC '+depth(r)+'× (주 '+r[12]+' + 보조 '+r[13]+')'+
   (r[11]!=null?'   ·   Pipeline '+r[11]+'×':'');
 el('depthCursor').style.left=(7+90*i/Math.max(1,n-1))+'%';
}
function overviewIndex(e){
 const rect=overview.getBoundingClientRect();
 return Math.max(0,Math.min(n-1,Math.round(((e.clientX-rect.left)/rect.width-.07)/.90*(n-1))));
}
overview.onpointermove=e=>showDepth(overviewIndex(e));
overview.onpointerleave=()=>showDepth(p);
overview.onclick=e=>{pick(overviewIndex(e));cv.focus({preventScroll:true})};
function pick(i,range=null){
 p=Math.min(n-1,Math.max(0,Math.round(i)));
 if(range)setRange(...range);else around();
 showDepth(p);
 pos.value=slider.value=p+1;variants.value=rows[p][10]?String(p):'';
 draw();
}
function info(i){
 const r=rows[i],t=total(r);
 el('summary').textContent='위치 '+(i+1)+'   ·   REF '+r[0]+'   ·   Major '+major(r)+'   ·   Depth '+depth(r)+'× (Primary '+r[12]+' + Supplementary '+r[13]+')   ·   겹침 제외 '+r[14]+'   ·   Mean BQ '+(r[8]??'–')+(r[10]?'   ◆ 보고된 변이':'');
 el('counts').replaceChildren();
 [...bases,'N','Del','Ins'].forEach((b,j)=>{
   const span=document.createElement('span'),label=document.createElement('b');
   label.style.color=colors[j]||'#52667e';label.textContent=b;
   span.append(label,' '+r[j+1]+(j<4&&t?' ('+(100*r[j+1]/t).toFixed(1)+'%)':''));
   el('counts').append(span);
 });
 el('ins').textContent=(t?'':'A/C/G/T 판독 없음  ')+(r[9]?'삽입 '+r[9]:'');
}
function draw(){
 const w=cv.clientWidth,h=272,d=window.devicePixelRatio||1,L=75;
 if(w<L+16)return;
 cv.width=w*d;cv.height=h*d;ctx.scale(d,d);
 const count=Math.min(n,Math.max(1,Math.floor((w-L-10)/spacing)));
 start=Math.min(n-count,Math.max(0,p-Math.floor(count/2)));end=start+count;
 step=Math.min(spacing*1.5,(w-L-10)/count);origin=L+step/2;
 const x=i=>origin+(i-start)*step;
 const text=(s,a,b,color='#52667e',font='11px system-ui')=>{
   ctx.textAlign='center';ctx.font=font;ctx.fillStyle=color;ctx.fillText(s,a,b);
 };
 function box(a,b,width,height,color){ctx.fillStyle=color;ctx.fillRect(a,b,width,height)}
 box(0,21,w,43,'#f5f8fc');
 box(x(p)-step/2,0,step,270,'#ffedbd');
 const maxD=Math.max(1,...rows.slice(start,end).map(depth));
 for(const [s,y] of [['REF',38],['Major',58],['100%',91],['50%',151],['0%',211],['Depth',241],[maxD+'×',258]])text(s,33,y);
 for(const y of [87,147,207,266])box(L,y,w-L-8,1,'#dbe3ed');
 for(let i=start;i<end;i++){
   const r=rows[i],a=x(i),m=major(r);
   const selected=regionStart<=regionEnd?i>=regionStart&&i<=regionEnd:i>=regionStart||i<=regionEnd;
   if(selected)box(a-step/2,20,step,2,'#2157be');
   const matched=active>=0 && (i-found[active].i+n)%n<span;
   if(matched){
     box(a-step/2,21,step,43,'#d3f4ee');
     box(a-step/2,65,step,142,'rgba(15,165,142,0.07)');
   }
   if((i+1)%5===0){text(i+1,a,14);box(a,65,1,142,'#e6ebf3')}
   if(r[10])text('◆',a,77,'#9b5706');
   if(m!=='–'&&r[0]!==m)box(a-step*.44,42,step*.88,20,'#ffd6cf');
   if(matched)box(a-step/2,target.value==='ref'?40:61,step,3,'#008875');
   [r[0],m].forEach((b,k)=>text(b,a,38+k*20,colors[bases.indexOf(b)]||'#677589','bold 15px monospace'));
   if(!total(r))text('–',a,184);
   if(r[6]||r[7])text((r[6]?'−':'')+(r[7]?'+':''),a,222,'#8547aa','bold 12px monospace');
   box(a-step*.43,266-37*depth(r)/maxD,step*.86,37*depth(r)/maxD,i===p?'#274dc8':'#94adcb');
 }
 // Join adjacent schematic peaks at the baseline. Preserve exact heights, including ties.
 for(let j=0;j<4;j++){
   ctx.beginPath();ctx.strokeStyle=colors[j];ctx.lineWidth=1.9;
   for(let i=start;i<end;i++){
     const r=rows[i],v=r[j+1];if(!v)continue;
     const a=x(i),b=207-120*v/total(r),s=step*(.49-j*.046);
     ctx.moveTo(a-s,207);ctx.bezierCurveTo(a-.32*s,207,a-.45*s,b,a,b);
     ctx.bezierCurveTo(a+.45*s,b,a+.32*s,207,a+s,207);
   }
   ctx.stroke();
 }
 info(p);
}
el('jump').onsubmit=e=>{e.preventDefault();pick(+pos.value-1)};
slider.oninput=()=>pick(+slider.value-1);
variants.onchange=()=>{if(variants.value!=='')pick(+variants.value)};
el('next').onclick=()=>pick(hits.find(i=>i>p)??hits[0]);
el('prev').onclick=()=>pick([...hits].reverse().find(i=>i<p)??hits[hits.length-1]);
el('plus').onclick=()=>{spacing=Math.min(60,spacing+6);draw()};
el('out').onclick=()=>{spacing=Math.max(15,spacing-6);draw()};
for(const [id,dir] of [['left',-1],['right',1]])el(id).onclick=()=>pick(p+dir*Math.max(1,Math.floor((end-start)/2)));
const index=e=>start+Math.round((e.clientX-cv.getBoundingClientRect().left-origin)/step);
cv.onpointerdown=e=>{
 const i=index(e);
 if(e.button!==0||i<start||i>=end)return;
 cv.focus({preventScroll:true});cv.setPointerCapture(e.pointerId);
 drag={id:e.pointerId,i};
};
cv.onpointermove=e=>{
 const i=index(e);
 if(drag&&drag.id===e.pointerId){
   const j=Math.max(start,Math.min(end-1,i));
   setRange(Math.min(drag.i,j),Math.max(drag.i,j));draw();
 }
 info(i>=start&&i<end?i:p);
};
cv.onpointerup=e=>{
 if(!drag||e.pointerId!==drag.id)return;
 const i=drag.i,j=Math.max(start,Math.min(end-1,index(e)));
 drag=null;
 if(j===i)pick(i);
 else pick(Math.min(i,j),[Math.min(i,j),Math.max(i,j)]);
};
cv.onpointercancel=()=>{drag=null;around();draw()};
cv.onpointerleave=()=>info(p);

cv.onkeydown=e=>{
 if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='c'){e.preventDefault();copyDNA();return}
 if(['ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();pick(p+(e.key==='ArrowLeft'?-1:1))}};
new ResizeObserver(draw).observe(cv);pick(p);
</script></html>"""
