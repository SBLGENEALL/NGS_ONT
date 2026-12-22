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


def preview_svg(df, position):
    """Native static preview even when embedded JavaScript is restricted."""
    from html import escape
    colors = ["#00864b", "#205dcf", "#141923", "#d62c3d"]
    start = max(0, min(position-11, len(df)-21))
    rows = list(df.iloc[start:start+21].itertuples(index=False))
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="940" height="262" viewBox="0 0 940 262">',
           '<rect width="940" height="262" fill="white"/>']
    def label(x,y,s,color="#465872",size=13):
        out.append(f'<text x="{x}" y="{y}" text-anchor="middle" font-family="monospace" font-size="{size}" fill="{color}">{escape(str(s))}</text>')
    for y,s in [(18,"Pos"),(40,"REF"),(61,"Major"),(84,"100%"),(144,"50%"),(204,"0%"),(228,"Depth"),(250,"Del/Ins")]:
        label(39,y,s)
    for y in (80,140,200):
        out.append(f'<path d="M80 {y}H930" stroke="#dbe2ec"/>')
    for j,r in enumerate(rows):
        x = 100+40*j
        if position == r.Pos:
            out.append(f'<rect x="{x-19}" width="38" height="260" fill="#ffdc75" opacity=".42"/>')
        counts = [r.A,r.C,r.G,r.T]
        major = BASES[counts.index(max(counts))] if counts.count(max(counts))==1 else "-"
        label(x,18,r.Pos,size=10)
        label(x,40,r.Ref)
        label(x,61,major,"#b43320" if major != r.Ref else "#203049")
        label(x,228,r.Depth,size=11)
        label(x,250,f"{r.Del}/{r.Ins}",size=10)
        for k,v in enumerate(counts):
            if v:
                y = 200 - 120*v/sum(counts)
                w = 20-2*k
                out.append(f'<path d="M{x-w} 200 C{x-5} 200 {x-w/2} {y} {x} {y} S{x+5} 200 {x+w} 200" fill="none" stroke="{colors[k]}" stroke-width="2"/>')
    return "".join(out) + "</svg>"


def render(st, bam, fasta, details, display):
    st.markdown("#### Site QC · 염기별 read 지지 수")
    st.caption("분석에 사용한 BAM 기준 · 원본 전체 FASTQ와 다를 수 있습니다. "
               "기존 variant 판정에는 영향을 주지 않습니다.")
    if not bam.is_file() or not fasta.is_file():
        st.info("Site QC에는 sorted BAM과 분석 당시의 reference FASTA가 필요합니다.")
        return
    key = f"site:{bam}:{bam.stat().st_mtime_ns}:{fasta.stat().st_mtime_ns}"
    if st.button("Interactive viewer 열기", key=key):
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
    name = bam.name.removesuffix(".sorted.bam")
    doc = trace_document(df, name)
    st.download_button("Interactive viewer 저장 (HTML)", doc.encode("utf-8"),
                       name + ".site_qc.html", "text/html", key=key+"html")
    st.caption("A 녹색 · C 파랑 · G 검정 · T 빨강 | 피크 높이는 ONT 염기별 지지율입니다. 실제 Sanger 신호가 아닙니다.")
    st.markdown("#### Interactive viewer")
    st.caption("뷰어 안을 클릭한 뒤 Ctrl+F 또는 ⌘F로 검색하세요. 그래프가 비어 있으면 저장한 HTML을 브라우저에서 열어보세요.")
    try:
        from streamlit.components.v1 import html as embed_html
        embed_html(doc, height=690, scrolling=True)
    except Exception as exc:
        st.warning(f"인터랙티브 그래프를 표시하지 못했습니다. {exc}")
    center = int(st.number_input("피크 미리보기 위치", min_value=1, max_value=len(df),
                                 value=hits[0] if hits else 1, key=key+"center"))
    st.image(preview_svg(df, center), use_container_width=True)
    display(df.iloc[center-1:center][["Pos","Ref","Depth","A","C","G","T","N","Del","Ins","MeanBQ"]])
    if hits:
        st.markdown("**보고된 변이 위치**")
        display(df[df.Reported][["Pos","Ref","Depth","A","C","G","T","N","Del","Ins","NonRef%","MeanBQ"]])


def trace_document(df, name):
    """Offline viewer. Each curve is an illustration of discrete support, not raw signal."""
    import html
    cols = ["Ref","A","C","G","T","N","Del","Ins","MeanBQ","Insertions","Reported"]
    data = df[cols].to_json(orient="values").replace("<", r"\u003c")
    return _TRACE.replace("__ROWS__", data).replace("__NAME__", html.escape(name))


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
<canvas tabindex="0" id="plot" aria-label="염기별 지지율과 depth. 좌우 방향키로 한 칸 이동"></canvas>
<div id="scroll"><input type="range" min="1" id="slider" aria-label="전체 서열 탐색"></div>
<article><div id="summary"></div><div id="counts"></div><div id="ins"></div></article>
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
 pick(i);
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
function pick(i){
 p=Math.min(n-1,Math.max(0,Math.round(i)));
 pos.value=slider.value=p+1;variants.value=rows[p][10]?String(p):'';
 draw();
}
function info(i){
 const r=rows[i],t=total(r);
 el('summary').textContent='위치 '+(i+1)+'   ·   REF '+r[0]+'   ·   Major '+major(r)+'   ·   Depth '+depth(r)+'×   ·   Mean BQ '+(r[8]??'–')+(r[10]?'   ◆ 보고된 변이':'');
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
cv.onpointermove=e=>{const i=index(e);info(i>=start&&i<end?i:p)};
cv.onpointerleave=()=>info(p);
cv.onclick=e=>{const i=index(e);if(i>=start&&i<end)pick(i)};
cv.onkeydown=e=>{if(['ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();pick(p+(e.key==='ArrowLeft'?-1:1))}};
new ResizeObserver(draw).observe(cv);pick(p);
</script></html>"""
