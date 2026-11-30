#!/usr/bin/env python3
"""Local, offline Streamlit UI for the ONT reference-mapping pipeline."""

from __future__ import annotations

import shutil
from concurrent.futures import ThreadPoolExecutor
import base64
import html
import json
import os
from pathlib import Path

import pandas as pd
import streamlit as st

try:
    import pyarrow  # noqa: F401
except (ImportError, ModuleNotFoundError):
    PYARROW_AVAILABLE = False
else:
    PYARROW_AVAILABLE = True

import sys


def _drop_stale_ont_ui_modules() -> None:
    """Re-import ont_ui modules whose source changed since they were loaded.

    The server runs with fileWatcherType=none, so Streamlit re-executes app.py
    on every rerun but keeps already-imported ont_ui modules in memory. After
    files are replaced on the server, a new app.py could otherwise meet an old
    ont_ui module (ImportError) until the whole server is restarted.
    """
    loaded = [key for key in sys.modules if key == "ont_ui" or key.startswith("ont_ui.")]
    if "_ont_ui_source_stamps" not in sys.modules:
        # First run of this app.py in a server that may already hold ont_ui
        # modules imported by an older app.py: start from a clean import.
        sys.modules["_ont_ui_source_stamps"] = type(sys)("_ont_ui_source_stamps")
        for stale in loaded:
            sys.modules.pop(stale, None)
        return
    stamps = sys.modules["_ont_ui_source_stamps"]
    for name, module in list(sys.modules.items()):
        if name != "ont_ui" and not name.startswith("ont_ui."):
            continue
        source = getattr(module, "__file__", None)
        try:
            mtime = os.path.getmtime(source) if source else None
        except OSError:
            mtime = None
        recorded = getattr(stamps, name.replace(".", "__"), None)
        if recorded is not None and mtime is not None and mtime != recorded:
            for stale in [key for key in sys.modules if key == "ont_ui" or key.startswith("ont_ui.")]:
                sys.modules.pop(stale, None)
            for key in list(vars(stamps)):
                if not key.startswith("__"):
                    delattr(stamps, key)
            return


def _record_ont_ui_stamps() -> None:
    stamps = sys.modules["_ont_ui_source_stamps"]
    for name, module in list(sys.modules.items()):
        if name == "ont_ui" or name.startswith("ont_ui."):
            source = getattr(module, "__file__", None)
            try:
                setattr(stamps, name.replace(".", "__"), os.path.getmtime(source))
            except (OSError, TypeError):
                pass


_drop_stale_ont_ui_modules()

from ont_ui.audit import append_usage_event
from ont_ui.batch import (
    BatchExecutionError,
    BatchPreparationError,
    BatchSettings,
    ServerPathUpload,
    build_sample_results_zip,
    collect_batch_results,
    natural_key,
    parse_uploaded_reference,
    active_batch_jobs,
    effective_cpu_allocation,
    completed_sample_count,
    follow_batch_job,
    latest_batch_job,
    log_tail,
    prepare_batch_job,
    run_batch_job,
    stop_batch_job,
    server_fastq_uploads,
    server_reference_uploads,
    uploaded_samples,
)
from ont_ui.fastq_qc import load_fastq_qc
from ont_ui.basecall import (
    KITS,
    BasecallError,
    BasecallSettings,
    available_models,
    basecall_job_state,
    basecall_jobs,
    basecall_log_tail,
    count_pod5,
    default_output_dir,
    detect_kit,
    dorado_executable,
    gpu_devices,
    gpu_summary,
    models_root,
    preferred_model,
    prepare_basecall_job,
    resolve_pod5_input,
    start_basecall_job,
    stop_basecall_job,
)
from ont_ui.sequences import (
    SequenceValidationError,
    sanitize_name,
)


_record_ont_ui_stamps()

REPOSITORY_ROOT = Path(__file__).resolve().parent
UI_RUN_ROOT = Path(
    os.environ.get("ONT_UI_RUN_ROOT", str(REPOSITORY_ROOT / "ui_runs"))
).expanduser().resolve()
LOG_ROOT = Path(
    os.environ.get("ONT_LOG_ROOT", str(REPOSITORY_ROOT / "usage_logs"))
).expanduser().resolve()
USAGE_LOG_PATH = LOG_ROOT / "analysis_usage.csv"
SERVER_DATA_ROOT = Path(
    os.environ.get("ONT_SERVER_ROOT", "/data")
).expanduser().resolve()
SERVER_BROWSER_START = Path(
    os.environ.get("ONT_SERVER_START", str(SERVER_DATA_ROOT))
).expanduser().resolve()
try:
    SERVER_BROWSER_START.relative_to(SERVER_DATA_ROOT)
except ValueError:
    SERVER_BROWSER_START = SERVER_DATA_ROOT

DEFAULT_ANALYSIS_SETTINGS: dict[str, dict[str, object]] = {
    "Batch analysis": {
        "experiment_name": "ONT_plasmid_batch",
        "threads": BatchSettings.threads,
        "parallel_jobs": BatchSettings.parallel_jobs,
        "screening_depth": BatchSettings.screening_depth,
        "variant_caller": BatchSettings.variant_caller,
        "medaka_model": BatchSettings.medaka_model,
        "medaka_device": BatchSettings.medaka_device,
        "medaka_gpu_slots": BatchSettings.medaka_gpu_slots,
        "min_length": 500,
        "min_quality": 10,
        "min_variant_quality": 20.0,
        "min_variant_depth": 10,
        "min_af": 0.80,
        "circular": True,
        "edge_margin": 50,
    },
}


def _display_table(frame: pd.DataFrame) -> None:
    """Render a table without making pyarrow mandatory in offline installs."""
    if PYARROW_AVAILABLE:
        try:
            st.dataframe(frame, use_container_width=True, hide_index=True)
            return
        except (ImportError, ModuleNotFoundError):
            pass
    def markdown_cell(value: object) -> str:
        if pd.isna(value):
            return ""
        return str(value).replace("\\", "\\\\").replace("|", "\\|").replace("\n", " ")

    columns = [markdown_cell(column) for column in frame.columns]
    rows = [
        "| " + " | ".join(markdown_cell(value) for value in row) + " |"
        for row in frame.itertuples(index=False, name=None)
    ]
    st.markdown(
        "\n".join(
            [
                "| " + " | ".join(columns) + " |",
                "| " + " | ".join("---" for _ in columns) + " |",
                *rows,
            ]
        )
    )


def _remember_server_uploads(
    state_key: str,
    uploads: list[ServerPathUpload],
) -> None:
    st.session_state[state_key] = [
        (str(item.source_path), item.name) for item in uploads
    ]


def _restore_server_uploads(state_key: str) -> list[ServerPathUpload]:
    stored = st.session_state.get(state_key, [])
    if not isinstance(stored, list):
        return []
    restored: list[ServerPathUpload] = []
    for item in stored:
        if not isinstance(item, (list, tuple)) or len(item) != 2:
            continue
        try:
            restored.append(ServerPathUpload(Path(str(item[0])), str(item[1])))
        except BatchPreparationError:
            continue
    return restored


def _clear_batch_assignments() -> None:
    for key in list(st.session_state):
        if str(key).startswith("assignment_"):
            st.session_state.pop(key, None)


def _inside_server_root(path: Path) -> bool:
    """Return True only for paths contained by the configured data root."""
    try:
        path.resolve().relative_to(SERVER_DATA_ROOT)
    except (OSError, ValueError):
        return False
    return True


def _select_browser_folder(state_key: str, folder: Path) -> None:
    """Persist a validated browser folder and clear any previous selection."""
    resolved = folder.resolve()
    if resolved.is_dir() and _inside_server_root(resolved):
        st.session_state[f"{state_key}_current"] = str(resolved)


def _server_folder_browser(
    title: str,
    state_key: str,
    file_suffixes: tuple[str, ...],
) -> Path | None:
    """Render a click-only server folder picker rooted at SERVER_DATA_ROOT."""
    if not SERVER_DATA_ROOT.is_dir():
        st.error("서버 data 폴더에 접근할 수 없습니다. 관리자에게 확인하세요.")
        return None

    current_raw = st.session_state.get(
        f"{state_key}_current", str(SERVER_BROWSER_START)
    )
    current = Path(str(current_raw)).expanduser().resolve()
    if not current.is_dir() or not _inside_server_root(current):
        current = SERVER_DATA_ROOT
        st.session_state[f"{state_key}_current"] = str(current)

    selected_raw = st.session_state.get(f"{state_key}_selected")
    selected = Path(str(selected_raw)).resolve() if selected_raw else None
    if selected is not None and (not selected.is_dir() or not _inside_server_root(selected)):
        selected = None
        st.session_state.pop(f"{state_key}_selected", None)

    with st.container(border=True):
        st.markdown(f"**{title}**")
        relative = current.relative_to(SERVER_DATA_ROOT)
        shown_path = SERVER_DATA_ROOT if str(relative) == "." else SERVER_DATA_ROOT / relative
        st.caption(f"현재 위치: {shown_path}")

        navigation = st.columns([1, 1, 3])
        with navigation[0]:
            st.button(
                "⬆ 상위",
                key=f"{state_key}_up",
                disabled=current == SERVER_DATA_ROOT,
                on_click=_select_browser_folder,
                args=(state_key, current.parent),
                use_container_width=True,
            )
        with navigation[1]:
            if st.button(
                "⌂ 시작 위치",
                key=f"{state_key}_root",
                disabled=current == SERVER_BROWSER_START,
                use_container_width=True,
            ):
                st.session_state[f"{state_key}_current"] = str(SERVER_BROWSER_START)
                st.rerun()

        try:
            child_folders = sorted(
                (item for item in current.iterdir() if item.is_dir()),
                key=lambda item: natural_key(item.name),
            )
            matching_files = sum(
                1
                for item in current.iterdir()
                if item.is_file() and item.name.lower().endswith(file_suffixes)
            )
        except PermissionError:
            st.error("이 폴더를 열 권한이 없습니다. 다른 폴더를 선택하세요.")
            child_folders = []
            matching_files = 0
        except OSError:
            st.error("폴더 목록을 읽을 수 없습니다.")
            child_folders = []
            matching_files = 0

        if child_folders:
            st.caption("폴더를 클릭해 이동하세요.")
            folder_columns = st.columns(3)
            for index, folder in enumerate(child_folders[:150]):
                with folder_columns[index % 3]:
                    st.button(
                        f"📁 {folder.name}",
                        key=f"{state_key}_dir_{index}_{folder.name}",
                        on_click=_select_browser_folder,
                        args=(state_key, folder),
                        use_container_width=True,
                    )
            if len(child_folders) > 150:
                st.warning("하위 폴더가 많아 이름순으로 150개만 표시합니다.")
        else:
            st.caption("표시할 하위 폴더가 없습니다.")

        st.caption(
            f"현재 폴더 바로 아래에서 지원 파일 {matching_files}개를 확인했습니다. "
            "선택하면 하위 폴더까지 함께 검색합니다."
        )
        choose, clear = st.columns([3, 1])
        with choose:
            if st.button(
                "✓ 이 폴더 사용",
                key=f"{state_key}_choose",
                type="primary",
                use_container_width=True,
            ):
                st.session_state[f"{state_key}_selected"] = str(current)
                st.session_state[f"{state_key}_reload"] = (
                    int(st.session_state.get(f"{state_key}_reload", 0)) + 1
                )
                st.rerun()
        with clear:
            if st.button(
                "선택 해제",
                key=f"{state_key}_clear",
                use_container_width=True,
            ):
                st.session_state.pop(f"{state_key}_selected", None)
                st.session_state[f"{state_key}_reload"] = (
                    int(st.session_state.get(f"{state_key}_reload", 0)) + 1
                )
                st.rerun()

        if selected is not None:
            st.success(f"선택됨: {selected.name or selected}")
    return selected


def _analysis_settings(mode: str) -> dict[str, object]:
    all_settings = st.session_state.setdefault("saved_analysis_settings", {})
    if not isinstance(all_settings, dict):
        all_settings = {}
        st.session_state["saved_analysis_settings"] = all_settings
    current = all_settings.get(mode)
    if not isinstance(current, dict):
        current = dict(DEFAULT_ANALYSIS_SETTINGS[mode])
        all_settings[mode] = current
    return current


def _close_settings_page() -> None:
    st.session_state["show_analysis_settings"] = False
    st.session_state["show_basecall_page"] = False


def _remember_identity_field(field: str) -> None:
    st.session_state[f"draft_{field}"] = st.session_state[field]


def _open_settings_page() -> None:
    st.session_state["show_analysis_settings"] = True
    st.session_state["show_basecall_page"] = False


def _open_basecall_page() -> None:
    st.session_state["show_basecall_page"] = True
    st.session_state["show_analysis_settings"] = False


def _load_branding() -> dict[str, str]:
    branding = {
        "organization": "PLASMID SEQUENCING",
        "title": "ONT Plasmid Analyzer",
        "subtitle": "Reference와 ONT sample 매칭 및 variant 분석",
        "badge": "LOCAL RESEARCH TOOL",
        "distributed_by": "Jongin Baek",
        "primary_color": "#2446C8",
        "secondary_color": "#23398C",
    }
    config_path = REPOSITORY_ROOT / "branding.local.json"
    if config_path.is_file():
        try:
            values = json.loads(config_path.read_text(encoding="utf-8"))
            if isinstance(values, dict):
                for key in branding:
                    if isinstance(values.get(key), str) and values[key].strip():
                        branding[key] = values[key].strip()
        except (OSError, json.JSONDecodeError):
            pass
    return branding


def _brand_identity(branding: dict[str, str]) -> str:
    for filename, mime in (
        ("branding_logo.svg", "image/svg+xml"),
        ("branding_logo.png", "image/png"),
    ):
        path = REPOSITORY_ROOT / filename
        if path.is_file():
            encoded = base64.b64encode(path.read_bytes()).decode("ascii")
            return (
                f'<img src="data:{mime};base64,{encoded}" '
                'alt="Organization logo" class="brand-logo-image">'
            )
    return f'<div class="brand-wordmark">{html.escape(branding["organization"])}</div>'


def _sidebar_brand_logo() -> str:
    for filename, mime in (
        ("branding_sidebar_logo.svg", "image/svg+xml"),
        ("branding_sidebar_logo.png", "image/png"),
    ):
        path = REPOSITORY_ROOT / filename
        if path.is_file():
            data = path.read_bytes()
            valid = (
                filename.endswith(".png") and data.startswith(b"\x89PNG\r\n\x1a\n")
            ) or (
                filename.endswith(".svg") and b"<svg" in data[:2048].lower()
            )
            if not valid:
                continue
            encoded = base64.b64encode(data).decode("ascii")
            return (
                f'<img src="data:{mime};base64,{encoded}" '
                'alt="Organization logo" class="sidebar-brand-logo">'
            )
    return ""


def _brand_header() -> None:
    branding = _load_branding()
    identity = _brand_identity(branding)
    markup = """
        <style>
        :root {
            --brand-primary: __PRIMARY__;
            --brand-secondary: __SECONDARY__;
            --ink: #17213A;
        }
        html { color-scheme:light; }
        .stApp { background: linear-gradient(180deg, #F6F8FC 0, #FFFFFF 240px); }
        #MainMenu { visibility:hidden; }
        [data-testid="stSidebarCollapsedControl"],
        [data-testid="stSidebarCollapseButton"] {
            visibility:visible !important; display:flex !important; z-index:1002;
        }
        .brand-shell {
            display:flex; align-items:center; justify-content:space-between; gap:24px;
            padding:22px 28px; border-radius:18px; color:white; margin-bottom:20px;
            background:linear-gradient(120deg, var(--brand-primary) 0%, var(--brand-secondary) 62%, #5268D3 100%);
            box-shadow:0 12px 34px rgba(20,40,160,.20);
        }
        .brand-wordmark { font:700 19px/1 Arial,sans-serif; letter-spacing:.02em; }
        .brand-logo-image { display:block; max-width:240px; max-height:52px; object-fit:contain; }
        .brand-title { font:700 30px/1.15 "Segoe UI",Arial,sans-serif; margin-top:12px; }
        .brand-subtitle { opacity:.85; margin-top:6px; font-size:14px; }
        .brand-pill {
            border:1px solid rgba(255,255,255,.45); border-radius:999px;
            padding:8px 13px; white-space:nowrap; font-size:12px; font-weight:600;
        }
        [data-testid="stMetric"] {
            background:#FFFFFF; border:1px solid #E3E8F3; border-radius:13px; padding:12px;
        }
        div[data-testid="stFileUploader"] section {
            background:#FBFCFF; border:1.5px dashed #8A98D6; border-radius:14px;
        }
        .status-clean { color:#087A55; font-weight:700; }
        .status-variant { color:var(--brand-primary); font-weight:700; }
        .status-review { color:#B05D00; font-weight:700; }
        .status-error { color:#B42318; font-weight:700; }
        </style>
        <div class="brand-shell">
          <div>
            __IDENTITY__
            <div class="brand-title">__TITLE__</div>
            <div class="brand-subtitle">__SUBTITLE__</div>
          </div>
          <div class="brand-pill">__BADGE__</div>
        </div>
        """
    replacements = {
        "__PRIMARY__": html.escape(branding["primary_color"]),
        "__SECONDARY__": html.escape(branding["secondary_color"]),
        "__IDENTITY__": identity,
        "__TITLE__": html.escape(branding["title"]),
        "__SUBTITLE__": html.escape(branding["subtitle"]),
        "__BADGE__": html.escape(branding["badge"]),
    }
    for token, value in replacements.items():
        markup = markup.replace(token, value)
    st.markdown(
        markup,
        unsafe_allow_html=True,
    )


def _uploaded_text(uploaded) -> str:
    if uploaded is None:
        return ""
    try:
        return uploaded.getvalue().decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise SequenceValidationError(
            "The sequence file is not UTF-8 text. Export it as FASTA or plain text."
        ) from exc


def _sequence_from_inputs(uploaded, pasted: str, default_name: str) -> SequenceRecord:
    if uploaded is not None:
        default_name = Path(uploaded.name).name.split(".")[0] or default_name
        return parse_single_sequence(_uploaded_text(uploaded), default_name=default_name)
    return parse_single_sequence(pasted, default_name=default_name)


def _variant_counts(events: tuple[VariantEvent, ...] | list[VariantEvent]) -> dict[str, int]:
    return {
        kind: sum(event.kind == kind for event in events)
        for kind in ("SNP", "Insertion", "Deletion", "Complex")
    }


def _variants_frame(events: tuple[VariantEvent, ...] | list[VariantEvent]) -> pd.DataFrame:
    rows = [event.as_row() for event in events]
    columns = [
        "Position",
        "Type",
        "REF",
        "ALT",
        "Length (bp)",
        "QUAL",
        "Depth",
        "Allele fraction",
        "Status",
        "Warnings",
        "Reference context",
    ]
    return pd.DataFrame(rows, columns=columns)


def _artifact_path(sample_dir: Path, sample_name: str, suffix: str) -> Path:
    return sample_dir / f"{sample_name}{suffix}"


def _fasta_length_and_n(path: Path) -> tuple[int, int]:
    if not path.is_file():
        return 0, 0
    sequence = "".join(
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith(">")
    )
    return len(sequence), sequence.upper().count("N")


def _percent(value: object, digits: int = 1) -> str:
    try:
        return f"{float(value):.{digits}%}"
    except (TypeError, ValueError):
        return "N/A"


def _download_file_button(label: str, path: Path, mime: str, key: str) -> None:
    if not path.is_file():
        return
    st.download_button(
        label,
        data=path.read_bytes(),
        file_name=path.name,
        mime=mime,
        key=key,
        use_container_width=True,
    )


def _sample_stage_rows(
    sample_dir: Path,
    sample: dict[str, object],
    pipeline_settings: dict[str, object],
) -> list[dict[str, str]]:
    name = str(sample.get("sample_name", "sample"))
    merged = sample_dir / f"{name}.merged.fastq.gz"
    filtered = sample_dir / f"{name}.filtered.fastq.gz"
    bam = sample_dir / f"{name}.sorted.bam"
    bai = sample_dir / f"{name}.sorted.bam.bai"
    flagstat = sample_dir / f"{name}.flagstat.txt"
    depth = sample_dir / f"{name}.depth.txt"
    raw_consensus = sample_dir / f"{name}.samtools.consensus.fasta"
    vcf = sample_dir / f"{name}.vcf.gz"
    final_consensus = sample_dir / f"{name}.consensus.fasta"
    report = sample_dir / f"{name}_report.md"
    qc_summary = load_fastq_qc(sample_dir / f"{name}.fastq_qc.json")
    merged_qc = qc_summary.get("merged")
    filtered_qc = qc_summary.get("filtered")
    if not isinstance(merged_qc, dict):
        merged_qc = {}
    if not isinstance(filtered_qc, dict):
        filtered_qc = {}
    merged_reads = int(merged_qc.get("reads", sample.get("merged_reads", 0)) or 0)
    filtered_reads_raw = filtered_qc.get("reads", sample.get("filtered_reads"))
    filtered_reads = int(filtered_reads_raw) if filtered_reads_raw is not None else None
    retained = (
        filtered_reads / merged_reads
        if filtered_reads is not None and merged_reads > 0
        else sample.get("retained_fraction")
    )
    effective_qc = filtered_qc or merged_qc
    merged_n50 = int(merged_qc.get("n50", sample.get("read_n50", 0)) or 0)
    merged_mean_q = float(
        merged_qc.get("mean_read_quality", sample.get("mean_read_quality", 0)) or 0
    )
    q30 = effective_qc.get("q30_read_fraction", sample.get("q30_read_fraction"))
    raw_length, raw_n = _fasta_length_and_n(raw_consensus)
    final_length, _ = _fasta_length_and_n(final_consensus)
    qc_requested = (
        int(pipeline_settings.get("min_read_length", 0) or 0) > 0
        or int(pipeline_settings.get("min_read_quality", 0) or 0) > 0
    )
    qc_state = "✅ Complete" if filtered.is_file() else "➖ Skipped"
    qc_detail = (
        "Filtered FASTQ 생성"
        if filtered.is_file()
        else ("QC 필터 미적용" if qc_requested else "QC filter 비활성화")
    )
    screening = qc_summary.get("screening")
    screening_note = ""
    if isinstance(screening, dict) and screening.get("sampled"):
        screening_note = (
            f"Screening {screening['selected_reads']:,}/{screening['available_reads']:,} reads · "
        )
    source = str(sample.get("variant_source", "bcftools"))
    return [
        {
            "Step": "1/6 · Merge reads",
            "상태": "✅ Complete" if merged.is_file() else "❌ Missing",
            "핵심 결과": (
                f"FASTQ {int(sample.get('input_file_count', 0) or 0)}개 → "
                f"{merged_reads:,} reads · N50 {merged_n50:,} bp · Mean Q {merged_mean_q:.1f}"
                if merged_reads
                else f"Input FASTQ {int(sample.get('input_file_count', 0) or 0)}개"
            ),
        },
        {
            "Step": "2/6 · QC filtering",
            "상태": qc_state,
            "핵심 결과": (
                f"{filtered_reads:,}/{merged_reads:,} reads retained ({_percent(retained)}) · "
                f"Q≥30 reads {_percent(q30)}"
                if filtered_reads is not None and merged_reads
                else qc_detail
            ),
        },
        {
            "Step": "3/6 · Mapping",
            "상태": "✅ Complete"
            if all(path.is_file() for path in (bam, bai, flagstat, depth))
            else "❌ Incomplete",
            "핵심 결과": (
                f"{screening_note}{int(sample.get('total_reads', 0) or 0):,} reads · "
                f"Mapping {float(sample['mapping_rate']):.1%} · "
                f"Mean depth {float(sample.get('mean_depth', 0)):.1f}× · "
                f"Coverage ≥10× {float(sample.get('coverage_10x', 0)):.1%}"
                if sample.get("mapping_rate") is not None
                else "Mapping 결과 없음"
            ),
        },
        {
            "Step": "4/6 · Raw consensus",
            "상태": "✅ Complete" if raw_consensus.is_file() else "❌ Missing",
            "핵심 결과": (
                f"{raw_length:,} bp · N base {raw_n:,}개"
                if raw_length
                else "Raw consensus 없음"
            ),
        },
        {
            "Step": "5/6 · Variant calling",
            "상태": "✅ Complete" if vcf.is_file() else "❌ Missing",
            "핵심 결과": (
                f"SNP {int(sample.get('snp', 0) or 0)} · "
                f"INS {int(sample.get('insertion', 0) or 0)} · "
                f"DEL {int(sample.get('deletion', 0) or 0)} · "
                f"PASS {int(sample.get('pass_variants', 0) or 0)} / "
                f"REVIEW {int(sample.get('review_variants', 0) or 0)} · {source}"
            ),
        },
        {
            "Step": "6/6 · Final result",
            "상태": "✅ Complete"
            if final_consensus.is_file() and report.is_file()
            else "❌ Incomplete",
            "핵심 결과": (
                f"Final consensus {final_length:,} bp · 판정 {sample.get('status', '')}"
                if final_length
                else "Final consensus 또는 report 없음"
            ),
        },
    ]


def _render_raw_result(state: dict[str, object]) -> None:
    run = state["run"]
    reference = state["reference"]
    assert isinstance(run, PipelineRunResult)
    assert isinstance(reference, SequenceRecord)
    sample = run.sample_name
    sample_dir = run.sample_dir
    thresholds = state["thresholds"]
    assert isinstance(thresholds, dict)

    flagstat_path = _artifact_path(sample_dir, sample, ".flagstat.txt")
    depth_path = _artifact_path(sample_dir, sample, ".depth.txt")
    vcf_path = _artifact_path(sample_dir, sample, ".vcf.gz")
    mapping = parse_flagstat(flagstat_path)
    depth, chart_points = read_depth(depth_path)
    events: list[VariantEvent] = []
    if vcf_path.is_file():
        events = parse_vcf_variants(
            vcf_path,
            reference_sequence=reference.sequence,
            min_quality=float(thresholds["min_quality"]),
            min_depth=int(thresholds["min_depth"]),
            min_allele_fraction=float(thresholds["min_af"]),
            edge_margin=int(thresholds["edge_margin"]),
            circular=bool(thresholds["circular"]),
        )

    passed = sum(event.status == "PASS" for event in events)
    review = len(events) - passed
    count = _variant_counts(events)

    st.divider()
    st.subheader("ONT analysis result")
    first = st.columns(6)
    first[0].metric(
        "Mapping rate",
        f"{mapping.mapping_rate:.2%}" if mapping.mapping_rate is not None else "N/A",
    )
    first[1].metric("Mean depth", f"{depth.mean_depth:,.1f}×")
    first[2].metric("≥1× coverage", f"{depth.coverage_1x:.2%}")
    first[3].metric("PASS variants", passed)
    first[4].metric("Review variants", review)
    first[5].metric("Total reads", f"{mapping.total_reads:,}" if mapping.total_reads is not None else "N/A")

    second = st.columns(4)
    second[0].metric("SNP / point mutation", count["SNP"])
    second[1].metric("Insertion", count["Insertion"])
    second[2].metric("Deletion", count["Deletion"])
    second[3].metric("≥10× coverage", f"{depth.coverage_10x:.2%}")

    st.caption(
        "PASS requires the selected QUAL, depth, allele-fraction, and reference-edge thresholds. "
        "All calls remain visible; borderline calls are marked REVIEW instead of being discarded."
    )

    if chart_points:
        st.markdown("#### Depth across reference")
        depth_frame = pd.DataFrame(chart_points, columns=["Position", "Depth"]).set_index("Position")
        if PYARROW_AVAILABLE:
            st.line_chart(depth_frame)
        else:
            st.caption(
                "현재 offline 환경의 pyarrow가 호환되지 않아 depth chart는 생략합니다. "
                "Mean depth와 coverage 결과에는 영향이 없습니다."
            )

    st.markdown("#### Variant calls")
    if events:
        _display_table(_variants_frame(events))
    elif vcf_path.is_file():
        st.success("No variant was called against the reference.")
    else:
        st.warning("VCF가 생성되지 않았습니다. 입력 파일과 Analysis settings를 확인하세요.")

    csv_data = variants_csv(events).encode("utf-8-sig")
    download_cols = st.columns(4)
    with download_cols[0]:
        st.download_button(
            "Variant table (CSV)",
            data=csv_data,
            file_name=f"{sample}_variants.csv",
            mime="text/csv",
            key=f"csv_{run.job_dir.name}",
            use_container_width=True,
        )
    with download_cols[1]:
        _download_file_button(
            "Original VCF.GZ", vcf_path, "application/gzip", f"vcf_{run.job_dir.name}"
        )
    with download_cols[2]:
        _download_file_button(
            "Consensus FASTA",
            _artifact_path(sample_dir, sample, ".consensus.fasta"),
            "text/plain",
            f"consensus_{run.job_dir.name}",
        )
    with download_cols[3]:
        _download_file_button(
            "Sample report",
            _artifact_path(sample_dir, sample, "_report.md"),
            "text/markdown",
            f"report_{run.job_dir.name}",
        )

    st.caption("대용량 BAM과 depth 파일은 서버에 안전하게 보관됩니다.")


def _result_status_html(status: str) -> str:
    css = {
        "CLEAN": "status-clean",
        "VARIANT": "status-variant",
        "REVIEW": "status-review",
        "ERROR": "status-error",
    }.get(status, "status-review")
    label = {
        "CLEAN": "● CLEAN",
        "VARIANT": "● VARIANT DETECTED",
        "REVIEW": "● REVIEW",
        "ERROR": "● ERROR",
    }.get(status, status)
    return f'<span class="{css}">{label}</span>'


_TIER_LABEL = {"sup": "SUP", "hac": "HAC", "fast": "FAST"}


def _render_read_diagnostics(sample: dict[str, object]) -> None:
    """Basecall model, full-length fraction, length histogram and prep hints."""
    model = sample.get("basecall_model")
    tier = str(sample.get("basecall_tier") or "")
    full_length = sample.get("full_length_read_fraction")
    n50_ratio = sample.get("n50_to_reference")
    cols = st.columns(3)
    cols[0].metric("Basecall model", _TIER_LABEL.get(tier, "Unknown"), help=str(model or "FASTQ header에 모델 정보 없음"))
    cols[1].metric(
        "Full-length reads",
        _percent(full_length) if full_length is not None else "N/A",
        help="Reference 길이의 90-110%인 read 비율입니다. Whole-plasmid 데이터에서는 높아야 정상입니다.",
    )
    cols[2].metric(
        "N50 / reference",
        f"{float(n50_ratio):.0%}" if n50_ratio is not None else "N/A",
        help="80% 미만이면 DNA 절단·분해, 복수 제한효소 자리, 짧은 오염 DNA를 의심합니다.",
    )
    histogram = sample.get("length_histogram")
    if isinstance(histogram, dict) and histogram.get("counts"):
        bin_size = int(histogram.get("bin_size", 1000))
        counts = {int(start): int(count) for start, count in histogram["counts"].items()}
        reference_length = int(sample.get("reference_length", 0) or 0)
        upper = max(counts) + bin_size
        if reference_length:
            upper = min(upper, max(3 * reference_length, 2 * bin_size))
        frame = pd.DataFrame(
            {
                "Read length (kb)": [start / 1000 for start in range(0, upper, bin_size)],
                "Reads": [counts.get(start, 0) for start in range(0, upper, bin_size)],
            }
        ).set_index("Read length (kb)")
        st.caption(
            f"Read length distribution ({bin_size // 1000} kb bins)"
            + (f" · reference {reference_length / 1000:.1f} kb" if reference_length else "")
        )
        st.bar_chart(frame, height=180)
    for hint in sample.get("qc_hints") or []:
        st.info(str(hint))


def _render_batch_results(result: dict[str, object], job) -> None:
    st.divider()
    st.subheader("최근 완료한 분석 결과")
    st.caption(f"실행 폴더 · {job.job_dir.name}")
    audit = result.get("audit", {})
    if isinstance(audit, dict) and audit:
        st.caption(
            f"Project: {audit.get('project_name', '')} · "
            f"User: {audit.get('user_name', '')} · "
            f"Completed: {audit.get('completed_at', '')}"
        )
    samples = result.get("samples", [])
    assert isinstance(samples, list)
    counts = {
        status: sum(sample.get("status") == status for sample in samples)
        for status in ("CLEAN", "VARIANT", "REVIEW", "ERROR")
    }
    metrics = st.columns(5)
    metrics[0].metric("Total samples", len(samples))
    metrics[1].metric("Clean", counts["CLEAN"])
    metrics[2].metric("Variant detected", counts["VARIANT"])
    metrics[3].metric("Review", counts["REVIEW"])
    metrics[4].metric("Error", counts["ERROR"])

    summary_rows = []
    for sample in samples:
        summary_rows.append(
            {
                "Reference": sample.get("reference_name"),
                "Sample #": sample.get("replicate"),
                "Sample ID": sample.get("sample_id", sample.get("barcode")),
                "Status": sample.get("status"),
                "Mapping rate (%)": (
                    float(sample["mapping_rate"]) * 100
                    if sample.get("mapping_rate") is not None
                    else None
                ),
                "Mean depth": sample.get("mean_depth"),
                "Coverage ≥1× (%)": (
                    float(sample["coverage_1x"]) * 100
                    if sample.get("coverage_1x") is not None
                    else None
                ),
                "SNP": sample.get("snp", 0),
                "Insertion": sample.get("insertion", 0),
                "Deletion": sample.get("deletion", 0),
            }
        )
    if summary_rows:
        summary_frame = pd.DataFrame(summary_rows)
        for column, suffix, decimals in (
            ("Mapping rate (%)", "%", 2),
            ("Coverage ≥1× (%)", "%", 2),
            ("Mean depth", "×", 1),
        ):
            summary_frame[column] = summary_frame[column].map(
                lambda value, s=suffix, d=decimals: ""
                if pd.isna(value)
                else f"{float(value):.{d}f}{s}"
            )
        _display_table(summary_frame)
    st.download_button(
        "Download complete summary (CSV)",
        data=str(result.get("summary_csv", "")).encode("utf-8-sig"),
        file_name=f"{job.experiment_name}_ONT_summary.csv",
        mime="text/csv",
        type="primary",
    )
    with st.expander(
        "Intermediate QC 및 결과 파일",
        expanded=False,
    ):
        st.caption("Sample 하나를 선택하면 1/6~6/6 진행 상태와 중간 결과를 확인할 수 있습니다.")
        if not samples:
            st.info("표시할 분석 결과가 없습니다.")
            return
        sample_options = {
            (
                f"{sample.get('reference_name')} · "
                f"{sample.get('sample_id', sample.get('barcode'))} · "
                f"{sample.get('status')}"
            ): sample
            for sample in samples
        }
        selected_label = st.selectbox(
            "Sample 선택",
            options=list(sample_options),
            key=f"intermediate_sample_{job.job_dir.name}",
            help="선택한 sample만 표시하여 대규모 batch에서도 UI 속도를 유지합니다.",
        )
        sample = sample_options[selected_label]
        st.markdown(_result_status_html(str(sample.get("status"))), unsafe_allow_html=True)
        result_root = result.get("result_root")
        sample_name = str(sample.get("sample_name", "sample"))
        sample_dir = Path(result_root) / sample_name if result_root else Path("/__missing__")

        st.markdown("#### Read QC")
        read_qc_metrics = st.columns(5)
        merged_reads = sample.get("merged_reads")
        filtered_reads = sample.get("filtered_reads")
        retained_fraction = sample.get("retained_fraction")
        read_n50 = sample.get("read_n50")
        mean_read_quality = sample.get("mean_read_quality")
        q10_fraction = sample.get("q10_read_fraction")
        q20_fraction = sample.get("q20_read_fraction")
        q30_fraction = sample.get("q30_read_fraction")
        read_qc_metrics[0].metric(
            "Merged reads", f"{int(merged_reads):,}" if merged_reads is not None else "N/A"
        )
        read_qc_metrics[1].metric(
            "Filtered reads", f"{int(filtered_reads):,}" if filtered_reads is not None else "Skipped"
        )
        read_qc_metrics[2].metric(
            "Retained", _percent(retained_fraction) if retained_fraction is not None else "N/A"
        )
        read_qc_metrics[3].metric(
            "Read N50", f"{int(read_n50):,} bp" if read_n50 is not None else "N/A"
        )
        read_qc_metrics[4].metric(
            "Mean read Q",
            f"{float(mean_read_quality):.1f}" if mean_read_quality is not None else "N/A",
        )
        st.caption(
            "Read quality distribution · "
            f"Q≥10 {_percent(q10_fraction)} · "
            f"Q≥20 {_percent(q20_fraction)} · "
            f"Q≥30 {_percent(q30_fraction)}"
        )
        _render_read_diagnostics(sample)

        st.markdown("#### Mapping 및 mutation summary")
        qc_metrics = st.columns(4)
        mapping_rate = sample.get("mapping_rate")
        qc_metrics[0].metric(
            "Mapping rate",
            f"{float(mapping_rate):.1%}" if mapping_rate is not None else "N/A",
        )
        qc_metrics[1].metric("Mean depth", f"{float(sample.get('mean_depth', 0)):.1f}×")
        qc_metrics[2].metric("Coverage ≥10×", f"{float(sample.get('coverage_10x', 0)):.1%}")
        qc_metrics[3].metric("Mutation", int(sample.get("variants", 0) or 0))

        pipeline_settings = result.get("pipeline_settings", {})
        if not isinstance(pipeline_settings, dict):
            pipeline_settings = {}
        st.markdown("#### 6-step analysis summary")
        _display_table(
            pd.DataFrame(_sample_stage_rows(sample_dir, sample, pipeline_settings))
        )

        if sample.get("status") == "ERROR":
            st.error(
                "분석이 중단되었습니다. 위 표에서 마지막으로 생성된 단계와 "
                "처음 Missing/Incomplete인 단계를 확인하세요."
            )
            return

        st.write(
            f"SNP **{sample.get('snp', 0)}** · "
            f"Insertion **{sample.get('insertion', 0)}** · "
            f"Deletion **{sample.get('deletion', 0)}**"
        )
        if sample.get("variant_source") == "samtools consensus review":
            st.caption(
                "Primary VCF에는 없지만 consensus 비교에서 확인된 mutation이므로 "
                "REVIEW로 표시했습니다."
            )
        details = sample.get("variant_details", [])
        if details:
            _display_table(pd.DataFrame(details))

        download_columns = st.columns(4)
        with download_columns[0]:
            _download_file_button(
                "Raw consensus",
                sample_dir / f"{sample_name}.samtools.consensus.fasta",
                "text/plain",
                f"raw_consensus_{job.job_dir.name}_{sample_name}",
            )
        with download_columns[1]:
            _download_file_button(
                "Final consensus",
                sample_dir / f"{sample_name}.consensus.fasta",
                "text/plain",
                f"final_consensus_{job.job_dir.name}_{sample_name}",
            )
        with download_columns[2]:
            _download_file_button(
                "Primary VCF",
                sample_dir / f"{sample_name}.vcf.gz",
                "application/gzip",
                f"primary_vcf_{job.job_dir.name}_{sample_name}",
            )
        with download_columns[3]:
            _download_file_button(
                "QC report",
                sample_dir / f"{sample_name}_report.md",
                "text/markdown",
                f"qc_report_{job.job_dir.name}_{sample_name}",
            )

        archive_state_key = f"complete_zip_{job.job_dir.name}_{sample_name}"
        st.caption(
            "Complete results ZIP에는 merged/filtered FASTQ, BAM/index, depth, VCF, "
            "Raw/Final consensus 및 report가 포함됩니다. 대용량 파일은 요청할 때만 생성합니다."
        )
        if st.button(
            "Complete results ZIP 준비",
            key=f"prepare_{archive_state_key}",
            help="선택한 sample의 모든 중간·최종 결과를 ZIP으로 묶습니다.",
        ):
            try:
                with st.spinner("전체 분석 결과를 ZIP으로 준비하고 있습니다…"):
                    destination = (
                        job.job_dir / "downloads" / f"{sample_name}_complete_results.zip"
                    )
                    archive_path = build_sample_results_zip(sample_dir, destination)
                    st.session_state[archive_state_key] = str(archive_path)
            except (BatchPreparationError, OSError) as exc:
                st.error(str(exc))

        prepared_archive = Path(str(st.session_state.get(archive_state_key, "")))
        if prepared_archive.is_file():
            archive_size_mb = prepared_archive.stat().st_size / (1024 * 1024)
            with prepared_archive.open("rb") as archive_handle:
                st.download_button(
                    f"Complete results ZIP 다운로드 · {archive_size_mb:,.1f} MB",
                    data=archive_handle,
                    file_name=prepared_archive.name,
                    mime="application/zip",
                    key=f"download_{archive_state_key}",
                    type="primary",
                    use_container_width=True,
                )


def _follow_existing_job(job) -> None:
    """Re-attach to a batch that was started in an earlier session and wait for it."""
    progress_box = st.empty()
    completed = completed_sample_count(job)
    progress_box.progress(
        min(1.0, completed / max(1, job.sample_count)),
        text=f"완료 {completed} / {job.sample_count} samples",
    )

    def show_line(line: str) -> None:
        nonlocal completed
        if " Done: " in line:
            completed += 1
            progress_box.progress(
                min(1.0, completed / max(1, job.sample_count)),
                text=f"완료 {completed} / {job.sample_count} samples",
            )

    # Replaying the log from the start re-counts finished samples.
    completed = 0
    try:
        with st.spinner("실행 중인 분석을 따라가는 중… 창을 닫아도 분석은 서버에서 계속됩니다."):
            follow_batch_job(job, on_line=show_line)
        result = collect_batch_results(job)
        result["audit"] = {"project_name": job.experiment_name, "user_name": "", "completed_at": "재연결된 분석"}
        st.session_state["batch_result"] = {"job": job, "result": result}
        progress_box.success(f"{job.sample_count} samples 분석을 완료했습니다.")
    except BatchExecutionError:
        st.error("분석이 실패했거나 중지되었습니다. pipeline.log를 확인하세요.")


def _render_active_batch_jobs(jobs) -> None:
    for job in jobs:
        done = completed_sample_count(job)
        st.warning(
            f"서버에서 분석이 실행 중입니다: `{job.job_dir.name}` · 완료 {done} / {job.sample_count} samples. "
            "브라우저를 닫거나 새로고침해도 분석은 계속됩니다. 끝날 때까지 새 분석 실행은 잠깁니다."
        )
        tail = log_tail(job, 12)
        if tail:
            st.code("\n".join(tail), language=None)
        cols = st.columns(3)
        if cols[0].button("진행 상황 새로고침", key=f"refresh_{job.job_dir.name}", use_container_width=True):
            st.rerun()
        if cols[1].button("완료까지 따라가기", key=f"follow_{job.job_dir.name}", use_container_width=True):
            _follow_existing_job(job)
        if cols[2].button("이 분석 중지", key=f"stop_{job.job_dir.name}", use_container_width=True):
            if stop_batch_job(job):
                st.info("중지 신호를 보냈습니다. 잠시 후 새로고침하세요.")


def _offer_latest_result() -> None:
    if st.session_state.get("batch_result"):
        return
    job = latest_batch_job(UI_RUN_ROOT, states=("completed",))
    if job is None:
        return
    if st.button(
        f"최근 완료된 분석 결과 불러오기 ({job.job_dir.name})",
        key="load_latest_batch",
        help="이전 세션에서 끝난 분석(브라우저가 닫혔던 경우 포함)의 결과를 다시 엽니다.",
    ):
        try:
            result = collect_batch_results(job)
        except (OSError, ValueError, KeyError) as exc:
            st.error(f"결과를 불러오지 못했습니다: {exc}")
            return
        result["audit"] = {"project_name": job.experiment_name, "user_name": "", "completed_at": "이전 세션"}
        st.session_state["batch_result"] = {"job": job, "result": result}
        st.rerun()


@st.fragment(run_every=1.0)
def _show_running_batch() -> None:
    active = st.session_state.get("running_batch")
    if active is None:
        return
    job, progress, future = active
    if not future.done():
        done = progress["done"]
        st.progress(min(done / job.sample_count, 1.0),
                    text=f"{job.job_dir.name} · 완료 {done} / {job.sample_count} samples")
        if st.button("이 분석 중지", key=f"stop_{job.job_dir.name}"):
            if stop_batch_job(job):
                st.info("중지 신호를 보냈습니다.")
        return
    try:
        result = future.result()
    except Exception as exc:
        st.session_state["batch_run_error"] = str(exc)
    else:
        st.session_state["batch_result"] = {"job": job, "result": result}
    del st.session_state["running_batch"]
    st.rerun()


def _batch_ont_tab(settings: dict[str, object]) -> None:
    st.title("Batch analysis")
    st.caption("폴더를 선택한 뒤 각 Reference에 분석할 ONT sample을 직접 지정하세요.")

    identity_panel = st.container(border=True)
    identity_panel.markdown("### 1 · 분석 정보")
    identity_panel.caption("이번 실행을 식별할 Project와 분석자 정보를 입력하세요.")
    identity_columns = identity_panel.columns(2)
    with identity_columns[0]:
        project_name = st.text_input(
            "Project name",
            value=st.session_state.get("draft_batch_project_name", str(settings.get("experiment_name", ""))),
            key="batch_project_name",
            on_change=_remember_identity_field,
            args=("batch_project_name",),
            help="이번 분석을 구분할 프로젝트명을 입력합니다.",
        ).strip()
    with identity_columns[1]:
        user_name = st.text_input(
            "User name",
            value=st.session_state.get("draft_batch_user_name", ""),
            key="batch_user_name",
            on_change=_remember_identity_field,
            args=("batch_user_name",),
            placeholder="분석자 이름",
            help="사용 기록에 남길 분석자 이름을 입력합니다.",
        ).strip()
    identity_panel.caption(
        "분석 시작·완료 시각과 Project/User 정보는 서버 사용 기록에 저장됩니다."
    )

    reference_panel = st.container(border=True)
    reference_panel.markdown("### 2 · Reference 입력")
    reference_panel.caption("분석 기준이 되는 FASTA 파일이 들어 있는 폴더를 선택하세요.")
    reference_is_selected = bool(st.session_state.get("reference_browser_selected"))
    with reference_panel.expander(
        "Reference 폴더 탐색",
        expanded=not reference_is_selected,
    ):
        reference_folder = _server_folder_browser(
            "서버 폴더",
            "reference_browser",
            (".fasta", ".fa", ".fna", ".txt"),
        )
    reference_reload = (
        str(reference_folder) if reference_folder else None,
        st.session_state.get("reference_browser_reload", 0),
    )
    if st.session_state.get("loaded_reference_folder") != reference_reload:
        st.session_state["loaded_reference_folder"] = reference_reload
        st.session_state.pop("loaded_server_references", None)
        _clear_batch_assignments()
        if reference_folder is not None:
            try:
                _remember_server_uploads(
                    "loaded_server_references",
                    list(server_reference_uploads(str(reference_folder))),
                )
            except BatchPreparationError as exc:
                reference_panel.error(str(exc))

    reference_uploads: list[object] = _restore_server_uploads(
        "loaded_server_references"
    )
    reference_uploads = sorted(
        reference_uploads,
        key=lambda item: natural_key(
            Path(str(getattr(item, "name", "reference"))).name
        ),
    )
    reference_names = [Path(item.name).name for item in reference_uploads]
    validation_errors: list[str] = []
    reference_rows: list[dict[str, object]] = []
    if len(set(reference_names)) != len(reference_names):
        validation_errors.append("Reference 파일명은 중복될 수 없습니다.")
    for item in reference_uploads:
        try:
            record = parse_uploaded_reference(item)
            reference_rows.append(
                {"Reference file": Path(item.name).name, "Length (bp)": len(record.sequence)}
            )
        except (BatchPreparationError, SequenceValidationError) as exc:
            validation_errors.append(str(exc))

    if reference_uploads:
        reference_panel.success(f"Reference {len(reference_uploads)}개 선택 완료")
        with reference_panel.expander(
            f"Reference 확인 · {len(reference_uploads)}개", expanded=False
        ):
            for row in reference_rows:
                st.write(f"• {row['Reference file']}  ·  {row['Length (bp)']:,} bp")
    for error in validation_errors:
        reference_panel.error(error)

    ont_panel = st.container(border=True)
    ont_panel.markdown("### 3 · ONT sample 입력")
    ont_panel.caption("분석이 끝난 ONT run 또는 fastq_pass 폴더를 선택하세요.")
    ont_is_selected = bool(st.session_state.get("ont_browser_selected"))
    with ont_panel.expander(
        "ONT 결과 폴더 탐색",
        expanded=not ont_is_selected,
    ):
        st.caption("sample 폴더들이 들어 있는 상위 폴더를 선택하세요.")
        ont_folder = _server_folder_browser(
            "서버 폴더",
            "ont_browser",
            (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".gz"),
        )
    ont_reload = (
        str(ont_folder) if ont_folder else None,
        st.session_state.get("ont_browser_reload", 0),
    )
    if st.session_state.get("loaded_ont_folder") != ont_reload:
        st.session_state["loaded_ont_folder"] = ont_reload
        st.session_state.pop("loaded_server_fastqs", None)
        _clear_batch_assignments()
        if ont_folder is not None:
            try:
                _remember_server_uploads(
                    "loaded_server_fastqs",
                    list(server_fastq_uploads(str(ont_folder))),
                )
            except BatchPreparationError as exc:
                ont_panel.error(str(exc))

    all_reads: list[object] = _restore_server_uploads("loaded_server_fastqs")
    grouped_reads = uploaded_samples(all_reads)
    detected_sample_ids = list(grouped_reads)
    if grouped_reads:
        ont_panel.success(f"ONT sample {len(grouped_reads)}개 선택 완료")

    mappings: list[dict[str, object]] = []
    selected_by_reference: dict[str, list[str]] = {}
    if reference_uploads and grouped_reads:
        assignment_panel = st.container(border=True)
        assignment_panel.markdown("### 4 · Reference별 ONT sample 선택")
        assignment_panel.caption(
            "이름이나 순서를 추정하지 않습니다. 분석할 조합을 직접 선택하세요."
        )
        assignment_columns = assignment_panel.columns(2)
        for index, reference_file in enumerate(reference_names, 1):
            with assignment_columns[(index - 1) % 2]:
                reference_label = Path(reference_file).stem
                selected_ids = st.multiselect(
                    reference_label,
                    options=detected_sample_ids,
                    key=f"assignment_{index}_{sanitize_name(reference_file, str(index))}",
                    help=(
                        "이 Reference와 비교할 ONT sample을 직접 선택합니다. "
                        "한 sample을 여러 Reference에 선택해도 됩니다."
                    ),
                    placeholder="ONT sample 선택",
                )
                selected_by_reference[reference_file] = list(selected_ids)

    for reference_file in reference_names:
        sample_ids = selected_by_reference.get(reference_file, [])
        if not sample_ids:
            continue
        mappings.append(
            {
                "reference": reference_file,
                "samples": [
                    {"name": sample_id, "files": grouped_reads[sample_id]}
                    for sample_id in sample_ids
                ],
            }
        )

    total_samples = sum(
        len(sample_ids) for sample_ids in selected_by_reference.values()
    )
    if total_samples:
        assignment_panel.success(
            f"분석 조합 {total_samples}개 선택 완료 · Reference {len(mappings)}개"
        )

    active = st.session_state.get("running_batch")
    can_run = (
        active is None
        and bool(mappings)
        and not validation_errors
        and total_samples > 0
        and bool(project_name)
        and bool(user_name)
    )
    if mappings and (not project_name or not user_name):
        st.warning("분석을 실행하려면 Project name과 User name을 입력하세요.")
    running_jobs = [j for j in active_batch_jobs(UI_RUN_ROOT)
                    if active is None or j.job_dir != active[0].job_dir]
    if running_jobs:
        _render_active_batch_jobs(running_jobs)
        can_run = False
    elif active is None:
        _offer_latest_result()
    depth = int(settings.get("screening_depth", BatchSettings.screening_depth))
    depth_label = f"{depth}×" if depth else "전체 reads (0)"
    threads_eff, parallel_eff, cores = effective_cpu_allocation(
        int(settings["threads"]), int(settings["parallel_jobs"]), max(1, total_samples)
    )
    st.caption(
        f"이번 분석 설정 · 샘플당 {threads_eff} threads × 동시 {parallel_eff} samples "
        f"(CPU {cores} cores 기준) · Screening depth {depth_label} · "
        f"Variant caller {settings.get('variant_caller', 'bcftools')}"
    )
    if st.button(
        f"Batch analysis 실행 ({total_samples} samples)",
        type="primary",
        disabled=not can_run,
        key="batch_run",
        use_container_width=True,
        help="확인한 Reference와 ONT sample 배정대로 분석합니다.",
    ):
        job = None

        def record_usage(event: str) -> str:
            return append_usage_event(
                USAGE_LOG_PATH,
                event=event,
                project_name=project_name,
                user_name=user_name,
                reference_count=len(mappings),
                analysis_count=total_samples,
                job_id=job.job_dir.name if job is not None else "",
            )

        try:
            missing_tools = [
                executable
                for executable in ("bash", "minimap2", "samtools", "bcftools")
                if not shutil.which(executable)
            ]
            if missing_tools:
                raise BatchPreparationError(
                    "필수 분석 프로그램이 없습니다: " + ", ".join(missing_tools)
                )
            batch_settings = BatchSettings(
                experiment_name=project_name,
                threads=int(settings["threads"]),
                parallel_jobs=int(settings["parallel_jobs"]),
                screening_depth=int(settings.get("screening_depth", BatchSettings.screening_depth)),
                min_read_length=int(settings["min_length"]),
                min_read_quality=int(settings["min_quality"]),
                min_variant_quality=float(settings.get("min_variant_quality", 20.0)),
                min_variant_depth=int(settings.get("min_variant_depth", 10)),
                min_allele_fraction=float(settings.get("min_af", 0.80)),
                circular=bool(settings.get("circular", True)),
                edge_margin=int(settings.get("edge_margin", 50)),
                variant_caller=str(settings.get("variant_caller", "bcftools")),
                medaka_model=str(settings.get("medaka_model", "")).strip(),
                medaka_device=str(settings.get("medaka_device", "gpu")),
                medaka_gpu_slots=int(settings.get("medaka_gpu_slots", 4)),
            )
            with st.spinner("Reference와 FASTQ를 분석 폴더에 준비하고 있습니다…"):
                job = prepare_batch_job(
                    UI_RUN_ROOT,
                    reference_uploads,
                    all_reads,
                    mappings,
                    batch_settings,
                )
            try:
                record_usage("STARTED")
            except OSError as exc:
                raise BatchPreparationError(
                    "사용 기록을 저장할 수 없어 분석을 시작하지 못했습니다."
                ) from exc
            progress = {"done": 0}

            def record_progress(line: str) -> None:
                if " Done: " in line:
                    progress["done"] += 1

            def analyze():
                # No Streamlit calls here: Settings navigation can end the UI run.
                try:
                    run_batch_job(REPOSITORY_ROOT, job, on_line=record_progress)
                    result = collect_batch_results(job)
                except Exception:
                    try:
                        record_usage("FAILED")
                    except OSError:
                        pass
                    raise
                try:
                    completed_at = record_usage("COMPLETED")
                except OSError:
                    completed_at = "기록 저장 실패"
                result["audit"] = {
                    "project_name": project_name, "user_name": user_name,
                    "completed_at": completed_at,
                }
                return result

            worker = ThreadPoolExecutor(max_workers=1)
            try:
                future = worker.submit(analyze)
                st.session_state["running_batch"] = (job, progress, future)
            finally:
                worker.shutdown(wait=False)
            st.rerun()
        except (BatchPreparationError, SequenceValidationError, OSError) as exc:
            try:
                record_usage("FAILED")
            except OSError:
                pass
            st.error(str(exc))

    if st.session_state.get("running_batch") is not None:
        _show_running_batch()
    error = st.session_state.pop("batch_run_error", None)
    if error:
        st.error(f"분석 실행 실패: {error}")
    batch_state = st.session_state.get("batch_result")
    if batch_state:
        _render_batch_results(batch_state["result"], batch_state["job"])

def _raw_ont_tab(settings: dict[str, object]) -> None:
    st.subheader("Raw Oxford Nanopore read analysis")
    st.write(
        "Run the existing NanoFilt → minimap2 → samtools → bcftools pipeline from the browser. "
        "For large runs, selecting a server folder avoids uploading or duplicating FASTQ files."
    )

    identity_cols = st.columns(2)
    with identity_cols[0]:
        experiment_name = st.text_input(
            "Experiment name",
            value="ONT_experiment",
            help="Name of the output experiment folder created under ui_runs.",
        )
    with identity_cols[1]:
        sample_name = st.text_input(
            "Sample / vector name",
            value="sample01",
            help="Short identifier used as the output file prefix.",
        )

    reference_file = st.file_uploader(
        "Reference FASTA or text",
        type=["fasta", "fa", "fna", "txt"],
        key="raw_ref_file",
        help="Upload one reference plasmid sequence in FASTA or plain-text format.",
    )
    reference_text = st.text_area(
        "Or paste reference DNA",
        height=150,
        placeholder=">sample01\nACGT...",
        key="raw_ref_text",
        help="Use this field instead of uploading a reference file.",
    )

    reads_mode = st.radio(
        "FASTQ input",
        ["Server folder or file path (recommended)", "Upload FASTQ files"],
        horizontal=True,
        help="Server paths avoid transferring large read files through the browser.",
    )
    reads_path = ""
    uploaded_reads = []
    if reads_mode.startswith("Server"):
        reads_path = st.text_input(
            "Path on this Linux server",
            placeholder="/data/user/MCET03/ONT_run/barcode01",
            help="Subfolders are searched recursively for FASTQ, FQ, and gzipped reads.",
        )
    else:
        uploaded_reads = st.file_uploader(
            "FASTQ / FASTQ.GZ",
            type=["fastq", "fq", "gz"],
            accept_multiple_files=True,
            key="raw_reads_upload",
            help="Upload one or more FASTQ/FASTQ.GZ files for this sample.",
        )
        st.caption("Browser upload is intended for smaller datasets; large ONT runs should use a server path.")

    threads = int(settings["threads"])
    min_length = int(settings["min_length"])
    min_read_quality = int(settings["min_read_quality"])
    caller = str(settings["caller"])
    pilon_jar = str(settings.get("pilon_jar", ""))
    pilon_mem = str(settings.get("pilon_mem", "16G"))
    min_variant_quality = float(settings["min_variant_quality"])
    min_variant_depth = int(settings["min_variant_depth"])
    min_af = float(settings["min_af"])
    circular = bool(settings["circular"])
    edge_margin = int(settings["edge_margin"])

    if st.button(
        "Run ONT analysis",
        type="primary",
        key="raw_run",
        help="Run the pipeline using the Analysis settings selected in the sidebar.",
    ):
        try:
            reference = _sequence_from_inputs(reference_file, reference_text, sample_name or "sample")
            analysis_settings = RawAnalysisSettings(
                experiment_name=experiment_name,
                sample_name=sample_name or reference.name,
                threads=int(threads),
                screening_depth=int(settings.get("screening_depth", BatchSettings.screening_depth)),
                min_read_length=int(min_length),
                min_read_quality=int(min_read_quality),
                variant_caller=caller,
                pilon_jar=pilon_jar,
                pilon_mem=pilon_mem,
            )
            missing = missing_dependencies(analysis_settings)
            if missing:
                raise PipelinePreparationError(
                    "Missing required program(s): " + ", ".join(missing) + ". Activate/update NGS_env first."
                )

            read_paths: list[Path] = []
            upload_streams = []
            if reads_mode.startswith("Server"):
                if not reads_path.strip():
                    raise PipelinePreparationError("Enter a server FASTQ file or folder path.")
                read_paths = find_fastq_files(Path(reads_path.strip()))
            else:
                if not uploaded_reads:
                    raise PipelinePreparationError("Upload at least one FASTQ/FASTQ.GZ file.")
                upload_streams = [(item.name, item) for item in uploaded_reads]

            job = prepare_job(
                UI_RUN_ROOT,
                reference,
                analysis_settings,
                read_paths=read_paths,
                uploaded_reads=upload_streams,
            )
            progress_placeholder = st.empty()

            def show_line(line: str) -> None:
                if "[" in line and "/6]" in line:
                    progress_placeholder.info("분석을 진행하고 있습니다…")

            with st.spinner("ONT pipeline is running. Keep this browser tab open…"):
                run = run_job(REPOSITORY_ROOT, job, on_line=show_line)
            progress_placeholder.success("Pipeline completed.")
            st.session_state["raw_result"] = {
                "run": run,
                "reference": SequenceRecord(run.sample_name, reference.sequence),
                "thresholds": {
                    "min_quality": float(min_variant_quality),
                    "min_depth": int(min_variant_depth),
                    "min_af": float(min_af),
                    "circular": bool(circular),
                    "edge_margin": int(edge_margin) if circular else 0,
                },
            }
        except (
            SequenceValidationError,
            PipelinePreparationError,
            PipelineExecutionError,
        ) as exc:
            st.error(str(exc))

    raw_state = st.session_state.get("raw_result")
    if raw_state:
        _render_raw_result(raw_state)


_STATE_LABEL = {
    "running": "🔄 실행 중", "completed": "✅ 완료", "failed": "❌ 실패",
    "stopped": "⏹ 중지됨", "interrupted": "⚠ 중단됨", "not_started": "대기",
}


def _basecall_page() -> None:
    st.subheader("Dorado basecalling (GPU)")
    st.caption(
        "POD5를 Dorado로 다시 basecalling하고 barcode별 FASTQ(`fastq_pass/barcodeNN`)로 정리합니다. "
        "SUP 모델을 쓰면 HAC보다 read Q가 높아지고(보통 Q20 이상) homopolymer·메틸화 자리 오류가 줄어듭니다."
    )
    dorado = dorado_executable()
    gpu = gpu_summary()
    cols = st.columns(3)
    cols[0].metric("Dorado", "사용 가능" if dorado else "없음", help=dorado or "PATH 또는 ONT_DORADO 환경변수로 지정")
    cols[1].metric("GPU", gpu.split(",")[0] if gpu else "없음", help=gpu or "nvidia-smi 없음")
    models = available_models()
    cols[2].metric("모델", f"{len(models)}개", help=f"모델 폴더: {models_root()} (ONT_DORADO_MODELS)")
    if not dorado:
        st.error("Dorado 실행 파일을 찾을 수 없습니다. 서버에 Dorado를 설치하고 PATH 또는 ONT_DORADO에 등록하세요.")

    jobs = basecall_jobs(UI_RUN_ROOT)
    running = [job for job in jobs if basecall_job_state(job.job_dir) == "running"]
    if jobs:
        st.markdown("#### 최근 basecalling 작업")
        for job in jobs[:5]:
            state = basecall_job_state(job.job_dir)
            with st.expander(
                f"{_STATE_LABEL.get(state, state)} · {Path(job.settings.model_path).name} · "
                f"{Path(job.settings.pod5_dir).name} → {job.settings.output_dir}",
                expanded=state == "running",
            ):
                tail = basecall_log_tail(job, 12)
                if tail:
                    st.code("\n".join(tail), language=None)
                if state == "running":
                    left, right = st.columns(2)
                    if left.button("진행 상황 새로고침", key=f"bc_refresh_{job.job_dir.name}", use_container_width=True):
                        st.rerun()
                    if right.button("이 작업 중지", key=f"bc_stop_{job.job_dir.name}", use_container_width=True):
                        if stop_basecall_job(job):
                            st.info("중지 신호를 보냈습니다. 잠시 후 새로고침하세요.")
                elif state == "completed":
                    st.success(
                        "완료. Batch analysis의 ONT 결과 폴더 탐색에서 다음 폴더를 선택하세요: "
                        f"`{job.settings.output_dir}`"
                    )

    st.markdown("#### 새 basecalling")
    if running:
        st.warning("GPU에서 basecalling이 이미 실행 중입니다. 끝난 뒤 새 작업을 시작하세요.")
    picked = _server_folder_browser("ONT run 폴더 (또는 POD5 폴더) 선택", "basecall_pod5", (".pod5",))
    pod5_dir, run_dir = resolve_pod5_input(picked) if picked else (None, None)
    pod5_count = count_pod5(pod5_dir) if pod5_dir else 0

    # Everything else is automatic: newest SUP model, all GPUs, kit from the
    # MinKNOW run files, output next to pod5_pass/fastq_pass in the run folder.
    model = preferred_model(models)
    model_path = str(model) if model else ""
    device_choices = gpu_devices()
    device = device_choices[0][1]
    detected_kit = detect_kit(pod5_dir) if pod5_dir else ""
    kit_choice: str | None = detected_kit or None
    if pod5_dir and not detected_kit:
        kit_choice = st.selectbox(
            "Kit (run 정보에서 찾지 못해 직접 선택)", list(KITS), index=None,
            format_func=lambda kit: kit or "barcode 없음",
            placeholder="시퀀싱에 사용한 kit를 선택하세요",
            help="Native barcoding → SQK-NBD114-96, Rapid barcoding → SQK-RBK114-96",
        )
    kit = kit_choice or ""
    output_dir = str(default_output_dir(run_dir, model_path)) if run_dir and model_path else ""
    if pod5_dir:
        summary = [
            f"- 입력: `{pod5_dir}` (POD5 {pod5_count}개)",
            f"- 모델: `{Path(model_path).name if model_path else '없음'}`",
            f"- Kit: `{kit or ('barcode 없음' if kit_choice == '' else '선택 필요')}`"
            + (" (run 정보에서 자동 감지)" if detected_kit else ""),
            f"- 장치: {device_choices[0][0]}",
            f"- 결과: `{output_dir}/fastq_pass/barcodeNN/`" if output_dir else "- 결과: -",
        ]
        st.markdown("\n".join(summary))

    blockers: list[str] = []
    if not dorado:
        blockers.append("Dorado 실행 파일을 찾지 못했습니다 (sidebar의 dorado 항목 확인).")
    if pod5_dir is None:
        blockers.append("ONT run 폴더(또는 pod5_pass 폴더)로 이동한 뒤 **✓ 이 폴더 사용**을 누르세요.")
    elif not pod5_count:
        blockers.append("선택한 폴더(하위 폴더 포함)에 .pod5 파일이 없습니다.")
    if not model_path.strip():
        blockers.append(f"Basecall 모델을 찾지 못했습니다. 모델 폴더: `{models_root()}`")
    elif not Path(model_path.strip()).is_dir():
        blockers.append(f"모델 폴더가 없습니다: `{model_path}`")
    if kit_choice is None:
        blockers.append("Kit를 선택하세요 (예: Native barcoding → SQK-NBD114-96).")
    if running:
        blockers.append("다른 basecalling 작업이 실행 중입니다.")
    if blockers:
        st.info("Basecalling을 시작하려면 다음을 확인하세요:\n\n" + "\n".join(f"- {item}" for item in blockers))
    can_start = not blockers
    if st.button("Basecalling 시작", type="primary", disabled=not can_start, use_container_width=True):
        try:
            job = prepare_basecall_job(
                UI_RUN_ROOT,
                BasecallSettings(
                    pod5_dir=str(pod5_dir), output_dir=output_dir.strip(),
                    model_path=model_path.strip(), kit_name=kit, device=device,
                ),
            )
            start_basecall_job(job)
        except (BasecallError, OSError) as exc:
            st.error(str(exc))
        else:
            st.success("Basecalling을 시작했습니다. 창을 닫아도 서버에서 계속 실행됩니다.")
            st.rerun()
    st.button("← 분석 화면으로", on_click=_close_settings_page, key="basecall_back")


def _restore_resource_defaults() -> None:
    current = _analysis_settings("Batch analysis")
    for key in ("threads", "parallel_jobs", "screening_depth"):
        current[key] = DEFAULT_ANALYSIS_SETTINGS["Batch analysis"][key]
        st.session_state[f"batch_resource_{key}"] = current[key]


def _settings_page() -> None:
    st.subheader("Analysis settings")
    st.caption("각 `?`에 커서를 올리면 설정 설명을 볼 수 있습니다.")
    current = _analysis_settings("Batch analysis")
    for key in ("threads", "parallel_jobs", "screening_depth"):
        default = DEFAULT_ANALYSIS_SETTINGS["Batch analysis"][key]
        st.session_state.setdefault(f"batch_resource_{key}", int(current.get(key, default)))
    with st.form("batch_settings_form"):
        updated: dict[str, object] = {}
        pipeline_col, threshold_col = st.columns(2)
        with pipeline_col:
            st.markdown("#### Pipeline")
            updated["experiment_name"] = st.text_input(
                "Experiment name",
                value=str(current["experiment_name"]),
                help="ui_runs 아래에 생성되는 결과 폴더명입니다.",
            )
            updated["threads"] = st.number_input(
                "Threads per sample (0 = auto)",
                min_value=0,
                max_value=max(1, os.cpu_count() or 1),
                key="batch_resource_threads",
                help="ONT sample 하나에 사용할 CPU threads입니다. 0(기본값)은 샘플 수와 CPU 코어 수로 자동 배분합니다: "
                     "샘플이 적으면 샘플당 최대 16 threads, 많으면 2 threads씩 더 많은 샘플을 동시에 처리합니다.",
            )
            updated["parallel_jobs"] = st.number_input(
                "Parallel samples (0 = auto)",
                min_value=0,
                max_value=max(1, os.cpu_count() or 1),
                key="batch_resource_parallel_jobs",
                help="동시에 처리할 ONT sample 수입니다. 0(기본값)은 CPU 코어 수 ÷ threads로 자동 설정합니다.",
            )
            updated["screening_depth"] = st.number_input(
                "Screening depth (×, 0 = all reads)",
                min_value=0,
                key="batch_resource_screening_depth",
                step=100,
                help="0은 전체 분석입니다. 양수는 QC 통과 reads에서 무작위로 뽑을 목표 입력량(×)입니다. "
                     "실제 매핑 depth는 달라질 수 있고, 저빈도 변이 검출력이 낮아질 수 있습니다.",
            )
            updated["min_length"] = st.number_input(
                "Minimum read length",
                min_value=0,
                value=int(current["min_length"]),
                step=50,
                help="이 길이보다 짧은 read를 제외합니다. Coverage가 낮으면 300을 고려하세요.",
            )
            updated["min_quality"] = st.number_input(
                "Minimum mean Q",
                min_value=0,
                value=int(current["min_quality"]),
                step=1,
                help="평균 Phred quality가 이 값보다 낮은 read를 제외합니다.",
            )
            caller_options = ["bcftools", "medaka"]
            current_caller = str(current.get("variant_caller", "bcftools"))
            updated["variant_caller"] = st.selectbox(
                "Variant caller",
                caller_options,
                index=caller_options.index(current_caller) if current_caller in caller_options else 0,
                help="bcftools: 빠른 통계 기반 호출(기본). medaka: ONT 신경망 기반 호출로 homopolymer 주변 "
                     "indel 판정이 더 정확합니다. medaka 실패 시 자동으로 bcftools로 대체합니다.",
            )
            updated["medaka_model"] = st.text_input(
                "medaka model (비우면 자동)",
                value=str(current.get("medaka_model", "")),
                help="비워두면 FASTQ header의 basecall 모델로 자동 선택합니다 "
                     "(예: ..._hac@v5.2.0 → r1041_e82_400bps_hac_variant_v5.0.0). 모델 이름 또는 파일 경로를 넣을 수 있습니다.",
            )
            device_options = ["gpu", "cpu"]
            current_device = str(current.get("medaka_device", "gpu"))
            updated["medaka_device"] = st.selectbox(
                "medaka device",
                device_options,
                index=device_options.index(current_device) if current_device in device_options else 0,
                help="gpu: CUDA GPU가 있으면 사용합니다. cpu: GPU를 사용하지 않습니다.",
            )
            updated["medaka_gpu_slots"] = st.number_input(
                "medaka GPU 동시 실행 수",
                min_value=1,
                max_value=32,
                value=int(current.get("medaka_gpu_slots", 4)),
                help="여러 샘플이 GPU를 동시에 쓰는 개수 상한입니다. 96 GB GPU는 4-8이면 충분합니다.",
            )
        with threshold_col:
            st.markdown("#### Variant review")
            updated["min_variant_quality"] = st.number_input(
                "Minimum QUAL",
                min_value=0.0,
                value=float(current.get("min_variant_quality", 20.0)),
                help="이 QUAL보다 낮은 variant는 REVIEW로 표시합니다.",
            )
            updated["min_variant_depth"] = st.number_input(
                "Minimum DP",
                min_value=0,
                value=int(current.get("min_variant_depth", 10)),
                help="이 read depth보다 낮은 variant는 REVIEW로 표시합니다.",
            )
            updated["min_af"] = st.number_input(
                "Minimum allele fraction",
                min_value=0.0,
                max_value=1.0,
                value=float(current.get("min_af", 0.80)),
                step=0.05,
                help="ALT allele을 지지하는 read 비율의 PASS 기준입니다.",
            )
            updated["circular"] = st.checkbox(
                "Circular plasmid/vector",
                value=bool(current.get("circular", True)),
                help="Plasmid origin을 가로지르는 alignment와 variant 좌표를 처리합니다.",
            )
            updated["edge_margin"] = st.number_input(
                "Edge margin (bp)",
                min_value=0,
                value=int(current.get("edge_margin", 50)),
                help="Linear reference일 때 양 끝에서 REVIEW 처리할 범위입니다.",
            )
        save_batch = st.form_submit_button("Batch settings 저장", type="primary")
    if save_batch:
        st.session_state["saved_analysis_settings"]["Batch analysis"] = updated
        st.success("Batch settings를 저장했습니다.")

    st.button("자동 CPU 배분 · 100× 기본값 적용", on_click=_restore_resource_defaults)

    st.button("← 분석 화면으로", on_click=_close_settings_page)


def _sidebar_tool_status() -> None:
    st.markdown("##### 분석 도구")
    rows = [("✅" if shutil.which(tool) else "❌", tool) for tool in ("minimap2", "samtools", "bcftools", "gzip", "bash")]
    rows.append(("✅", "read QC/filter · built-in"))
    medaka = shutil.which("medaka_variant") or shutil.which("medaka_haploid_variant")
    rows.append(("✅" if medaka else "⚪", "medaka · optional caller"))
    rows.append(("✅" if dorado_executable() else "⚪", "dorado · basecalling"))
    gpu = gpu_summary()
    rows.append(("✅" if gpu else "⚪", f"GPU · {gpu.split(',')[0] if gpu else '없음'}"))
    st.markdown(
        '<div class="sidebar-tools">'
        + "".join(f"<div>{icon} {html.escape(label)}</div>" for icon, label in rows)
        + "</div>",
        unsafe_allow_html=True,
    )

def _sidebar() -> dict[str, object]:
    branding = _load_branding()
    logo = _sidebar_brand_logo()
    wordmark = html.escape(branding["organization"]).replace(" ", "<br>", 1)
    fallback_logo = f'<div class="sidebar-brand-wordmark">{wordmark}</div>'
    with st.sidebar:
        st.markdown(
            """
            <style>
            [data-testid="stSidebar"] {
                background:
                    radial-gradient(circle at 78% 18%, rgba(212,180,255,.72), transparent 31%),
                    linear-gradient(155deg, #172EAE 0%, #4A38D0 53%, #A978EE 100%);
            }
            [data-testid="stSidebar"] [data-testid="stSidebarContent"] {
                padding-bottom:230px;
            }
            [data-testid="stSidebar"] h1,
            [data-testid="stSidebar"] h2,
            [data-testid="stSidebar"] h3,
            [data-testid="stSidebar"] h4,
            [data-testid="stSidebar"] p,
            [data-testid="stSidebar"] label,
            [data-testid="stSidebar"] span {
                color:#FFFFFF;
            }
            [data-testid="stSidebar"] [data-testid="stCaptionContainer"] p {
                color:rgba(255,255,255,.76);
            }
            [data-testid="stSidebar"] [data-testid="stNumberInput"] input {
                background:rgba(255,255,255,.96);
                color:#17213A;
            }
            [data-testid="stSidebar"] button {
                background:rgba(255,255,255,.14);
                color:#FFFFFF;
                border-color:rgba(255,255,255,.38);
            }
            [data-testid="stSidebar"] button:hover {
                background:rgba(255,255,255,.23);
                border-color:rgba(255,255,255,.72);
            }
            [data-testid="stSidebar"] [data-testid="stButton"] button[kind="primary"] {
                min-height:3.45rem; font-size:1.12rem; font-weight:750;
                background:rgba(255,255,255,.96); color:#2639A7;
                border:0; box-shadow:0 8px 22px rgba(17,26,100,.24);
            }
            [data-testid="stSidebar"] [data-testid="stButton"] button[kind="primary"] p {
                color:#2639A7;
            }
            /* Dorado + Settings pinned to the bottom, directly above the
               company logo footer (which sits at bottom:1rem, ~84px tall). */
            .st-key-sidebar_bottom_nav {
                position:fixed; left:1.5rem; bottom:7rem; width:220px;
                z-index:1000; gap:0.45rem;
            }
            /* Compact tool checklist so it stays clear of the pinned buttons. */
            .sidebar-tools div {
                color:rgba(255,255,255,.76); font-size:0.875rem; line-height:1.85;
            }
            /* Very short windows: buttons and logo flow under the list
               instead of overlapping it. */
            @media (max-height: 700px) {
                .st-key-sidebar_bottom_nav { position:static; width:auto; margin-top:0.8rem; }
                .sidebar-brand-footer { position:static; width:auto; margin-top:1rem; padding:4px 0; }
                [data-testid="stSidebar"] [data-testid="stSidebarContent"] { padding-bottom:1.5rem; }
            }
            .sidebar-brand-footer {
                position:fixed; left:1.5rem; bottom:1rem; width:220px;
                box-sizing:border-box; z-index:999; padding:4px 8px;
                background:transparent; border:0; box-shadow:none;
            }
            .sidebar-brand-logo {
                display:block; width:100%; height:52px; object-fit:contain;
                object-position:center; margin:0 auto;
            }
            .sidebar-brand-wordmark {
                color:#FFFFFF; font:800 18px/1.12 "Segoe UI",Arial,sans-serif;
                letter-spacing:.08em; text-align:left; padding:0;
                white-space:pre-line; text-shadow:0 2px 8px rgba(21,27,88,.25);
            }
            .sidebar-brand-credit {
                color:rgba(255,255,255,.78); font:500 11px/1.35 "Segoe UI",Arial,sans-serif;
                text-align:left; margin-top:7px;
            }
            </style>
            """,
            unsafe_allow_html=True,
        )
        st.markdown("### ONT Plasmid Analyzer")
        st.caption("ONT plasmid 변이 분석")

        st.button(
            "🧬  Batch analysis",
            type="primary",
            use_container_width=True,
            on_click=_close_settings_page,
            help="분석 화면으로 이동합니다.",
        )
        _sidebar_tool_status()

        with st.container(key="sidebar_bottom_nav"):
            st.button(
                "⚡ Dorado basecalling (GPU)",
                type="secondary",
                use_container_width=True,
                on_click=_open_basecall_page,
                help="POD5를 Dorado SUP 모델로 다시 basecalling하고 barcode별 FASTQ로 정리합니다.",
            )
            st.button(
                "⚙ Analysis settings",
                type="secondary",
                use_container_width=True,
                on_click=_open_settings_page,
                help="선택한 분석의 설정을 가운데 화면에서 변경합니다.",
            )
        st.markdown(
            (
                '<div class="sidebar-brand-footer">'
                f'{logo or fallback_logo}<div class="sidebar-brand-credit">'
                f'Distributed by {html.escape(branding["distributed_by"])}</div></div>'
            ),
            unsafe_allow_html=True,
        )

    return dict(_analysis_settings("Batch analysis"))

def main() -> None:
    st.set_page_config(
        page_title="ONT Plasmid Analyzer",
        page_icon="🧬",
        layout="wide",
    )
    settings = _sidebar()
    _brand_header()
    if st.session_state.get("show_analysis_settings", False):
        _settings_page()
    elif st.session_state.get("show_basecall_page", False):
        _basecall_page()
    else:
        _batch_ont_tab(settings)


if __name__ == "__main__":
    main()
