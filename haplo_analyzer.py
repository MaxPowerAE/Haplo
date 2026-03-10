#!/usr/bin/env python3
"""GUI-приложение для анализа Y-DNA и mtDNA гаплогрупп из VCF.

Функции:
- Автоопределение сборки (hg17/hg18/hg19) по header и сверка по содержимому.
- Учет формата, где ALT='.' означает совпадение с референсом.
- Загрузка SNP-справочников из сети (с кэшем) для Y и MT.
- Анализ до терминального SNP по найденным совпадениям.
- GUI (Tkinter) с прогрессом, стадиями, логом и отчетом.
- Checkpoint: возобновление после перезапуска без потери прогресса.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import threading
import time
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple
from urllib.request import urlopen


try:
    import requests  # type: ignore
except ModuleNotFoundError:
    requests = None


APP_DIR = Path.home() / ".haplo_analyzer"
CACHE_DIR = APP_DIR / "cache"
CHECKPOINT_FILE = APP_DIR / "checkpoint.json"
DATA_FILE = CACHE_DIR / "haplo_reference_cache.json"


Y_DNA_DATASETS = [
    # Формат CSV: name,position,ref,alt,parent
    "https://raw.githubusercontent.com/23andMe/yhaplo/master/data/variants.csv",
]

MT_DNA_DATASETS = [
    # Демонстрационный источник (можно заменить на свой curated CSV)
    "https://raw.githubusercontent.com/genomicsITER/mtDNA-haplogroup-reference/main/mtdna_snps.csv",
]


def ensure_dependencies() -> Dict[str, bool]:
    """Проверка доступности внешних библиотек без обязательной установки."""
    return {"requests": requests is not None}


DEPENDENCIES = ensure_dependencies()


@dataclass
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str


@dataclass
class HaploMarker:
    haplogroup: str
    position: int
    ref: str
    alt: str
    parent: str


class ProgressStore:
    def __init__(self, path: Path) -> None:
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def save(self, payload: Dict) -> None:
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        tmp.replace(self.path)

    def load(self) -> Optional[Dict]:
        if not self.path.exists():
            return None
        return json.loads(self.path.read_text(encoding="utf-8"))


class VCFAnalyzer:
    HEADER_REF_HINTS = {
        "hg17": ["build 35", "hg17", "ncbi35"],
        "hg18": ["build 36", "hg18", "ncbi36"],
        "hg19": ["build 37", "hg19", "grch37"],
    }

    def __init__(self, vcf_path: Path, logger: Callable[[str], None]) -> None:
        self.vcf_path = vcf_path
        self.logger = logger

    def _open(self):
        if self.vcf_path.suffix == ".gz":
            return gzip.open(self.vcf_path, "rt", encoding="utf-8", errors="ignore")
        return open(self.vcf_path, "r", encoding="utf-8", errors="ignore")

    def detect_build(self) -> Tuple[str, str]:
        header_lines = []
        contigs: Dict[str, int] = {}
        with self._open() as handle:
            for line in handle:
                if line.startswith("##"):
                    header_lines.append(line.strip().lower())
                    if line.lower().startswith("##contig") and "length=" in line.lower():
                        try:
                            cid = line.split("ID=")[1].split(",")[0].replace("<", "")
                            length = int(line.lower().split("length=")[1].split(">")[0].split(",")[0])
                            contigs[cid] = length
                        except Exception:
                            pass
                elif line.startswith("#"):
                    continue
                else:
                    break

        text = "\n".join(header_lines)
        header_guess = "unknown"
        for build, hints in self.HEADER_REF_HINTS.items():
            if any(h in text for h in hints):
                header_guess = build
                break

        content_guess = self._content_build_guess(contigs)
        final = content_guess if content_guess != "unknown" else header_guess
        reason = f"header={header_guess}, content={content_guess}"
        return final, reason

    @staticmethod
    def _content_build_guess(contigs: Dict[str, int]) -> str:
        chr1 = contigs.get("1") or contigs.get("chr1")
        if chr1 is None:
            return "unknown"
        # Эвристика по длине chr1
        if abs(chr1 - 247249719) < 10000:
            return "hg18"
        if abs(chr1 - 249250621) < 10000:
            return "hg19"
        if abs(chr1 - 245522847) < 10000:
            return "hg17"
        return "unknown"

    def parse_variants(self, progress_cb: Callable[[float], None]) -> Tuple[List[Variant], List[Variant]]:
        y_vars: List[Variant] = []
        mt_vars: List[Variant] = []
        file_size = self.vcf_path.stat().st_size
        processed_bytes = 0

        with self._open() as handle:
            for line in handle:
                processed_bytes += len(line.encode("utf-8", errors="ignore"))
                if line.startswith("#"):
                    progress_cb(min(0.95, processed_bytes / max(file_size, 1)))
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 5:
                    continue
                chrom, pos, _vid, ref, alt = parts[:5]
                chrom_norm = chrom.lower().replace("chr", "")
                if chrom_norm not in {"y", "m", "mt"}:
                    progress_cb(min(0.95, processed_bytes / max(file_size, 1)))
                    continue

                # В этом формате '.' обозначает совпадение с референсом.
                eff_alt = ref if alt == "." else alt.split(",")[0]
                variant = Variant(chrom=chrom_norm, pos=int(pos), ref=ref, alt=eff_alt)
                if chrom_norm == "y":
                    y_vars.append(variant)
                else:
                    mt_vars.append(variant)

                progress_cb(min(0.95, processed_bytes / max(file_size, 1)))

        progress_cb(1.0)
        self.logger(f"Извлечено вариантов: Y={len(y_vars)}, MT={len(mt_vars)}")
        return y_vars, mt_vars


class HaploReferenceLoader:
    def __init__(self, logger: Callable[[str], None]) -> None:
        self.logger = logger
        CACHE_DIR.mkdir(parents=True, exist_ok=True)

    def _download_csv_rows(self, url: str) -> List[Dict[str, str]]:
        self.logger(f"Загрузка справочника: {url}")
        if DEPENDENCIES.get("requests"):
            response = requests.get(url, timeout=30)  # type: ignore[name-defined]
            response.raise_for_status()
            text = response.text
        else:
            with urlopen(url, timeout=30) as response:  # nosec B310
                text = response.read().decode("utf-8", errors="ignore")
        rows = list(csv.DictReader(text.splitlines()))
        return rows

    def load(self) -> Dict[str, List[HaploMarker]]:
        if DATA_FILE.exists() and (time.time() - DATA_FILE.stat().st_mtime < 7 * 24 * 3600):
            self.logger("Используется локальный кэш SNP-справочников")
            payload = json.loads(DATA_FILE.read_text(encoding="utf-8"))
            return {
                "y": [HaploMarker(**x) for x in payload.get("y", [])],
                "mt": [HaploMarker(**x) for x in payload.get("mt", [])],
            }

        y_markers = self._load_markers(Y_DNA_DATASETS)
        mt_markers = self._load_markers(MT_DNA_DATASETS)

        data = {
            "y": [asdict(m) for m in y_markers],
            "mt": [asdict(m) for m in mt_markers],
        }
        DATA_FILE.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
        return {"y": y_markers, "mt": mt_markers}

    @staticmethod
    def _to_marker(row: Dict[str, str]) -> Optional[HaploMarker]:
        required = ("name", "position", "ref", "alt", "parent")
        if not all(k in row for k in required):
            return None
        try:
            return HaploMarker(
                haplogroup=row["name"].strip(),
                position=int(row["position"]),
                ref=row["ref"].strip(),
                alt=row["alt"].strip(),
                parent=row["parent"].strip(),
            )
        except (ValueError, TypeError):
            return None

    def _load_markers(self, urls: List[str]) -> List[HaploMarker]:
        markers: List[HaploMarker] = []
        for url in urls:
            try:
                rows = self._download_csv_rows(url)
                for row in rows:
                    marker = self._to_marker(row)
                    if marker:
                        markers.append(marker)
            except Exception as exc:
                self.logger(f"Не удалось загрузить {url}: {exc}")
        return markers


class HaplogroupEngine:
    @staticmethod
    def terminal_haplogroup(sample_vars: List[Variant], markers: List[HaploMarker]) -> Dict[str, object]:
        by_pos = {v.pos: v for v in sample_vars}
        matched = []
        for marker in markers:
            var = by_pos.get(marker.position)
            if not var:
                continue
            if var.ref.upper() == marker.ref.upper() and var.alt.upper() == marker.alt.upper():
                matched.append(marker)

        if not matched:
            return {
                "haplogroup": "undetermined",
                "terminal_snp": "n/a",
                "matched_count": 0,
                "confidence": 0.0,
            }

        # Эвристика терминальности: самая "глубокая" ветка по длине названия + позиция.
        matched.sort(key=lambda m: (len(m.haplogroup), m.position))
        terminal = matched[-1]
        confidence = min(0.99, len(matched) / max(20, len(markers) or 1))
        return {
            "haplogroup": terminal.haplogroup,
            "terminal_snp": f"{terminal.haplogroup}@{terminal.position}{terminal.ref}>{terminal.alt}",
            "matched_count": len(matched),
            "confidence": round(confidence, 3),
        }


def analyze_vcf(
    vcf_path: Path,
    checkpoint: ProgressStore,
    log: Callable[[str], None],
    stage_cb: Callable[[str], None],
    progress_cb: Callable[[float], None],
) -> Dict:
    state = checkpoint.load() or {}
    current_hash = hashlib.sha256(vcf_path.read_bytes()).hexdigest()

    if state.get("vcf_hash") != current_hash:
        state = {"vcf_hash": current_hash, "done": []}

    analyzer = VCFAnalyzer(vcf_path, logger=log)

    if "build" not in state.get("done", []):
        stage_cb("Определение сборки референса")
        build, reason = analyzer.detect_build()
        state["build"] = {"build": build, "reason": reason}
        state.setdefault("done", []).append("build")
        checkpoint.save(state)

    if "refs" not in state.get("done", []):
        stage_cb("Загрузка SNP-справочников из сети")
        refs = HaploReferenceLoader(logger=log).load()
        state["refs"] = {
            "y": [asdict(m) for m in refs["y"]],
            "mt": [asdict(m) for m in refs["mt"]],
        }
        state.setdefault("done", []).append("refs")
        checkpoint.save(state)
    else:
        refs = {
            "y": [HaploMarker(**x) for x in state["refs"]["y"]],
            "mt": [HaploMarker(**x) for x in state["refs"]["mt"]],
        }

    if "parse" not in state.get("done", []):
        stage_cb("Парсинг VCF")
        y_vars, mt_vars = analyzer.parse_variants(progress_cb)
        state["variants"] = {
            "y": [asdict(v) for v in y_vars],
            "mt": [asdict(v) for v in mt_vars],
        }
        state.setdefault("done", []).append("parse")
        checkpoint.save(state)
    else:
        y_vars = [Variant(**x) for x in state["variants"]["y"]]
        mt_vars = [Variant(**x) for x in state["variants"]["mt"]]

    if "analysis" not in state.get("done", []):
        stage_cb("Определение гаплогрупп")
        y_result = HaplogroupEngine.terminal_haplogroup(y_vars, refs["y"])
        mt_result = HaplogroupEngine.terminal_haplogroup(mt_vars, refs["mt"])
        state["result"] = {
            "build": state["build"],
            "y": y_result,
            "mt": mt_result,
        }
        state.setdefault("done", []).append("analysis")
        checkpoint.save(state)

    return state["result"]


def main_gui() -> None:
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk

    root = tk.Tk()
    root.title("Haplo Analyzer (Y-DNA + mtDNA)")
    root.geometry("840x620")

    selected_file = tk.StringVar()
    stage_var = tk.StringVar(value="Ожидание файла")
    progress_var = tk.DoubleVar(value=0.0)

    top = ttk.Frame(root, padding=10)
    top.pack(fill="x")

    ttk.Label(top, text="VCF файл:").pack(side="left")
    entry = ttk.Entry(top, textvariable=selected_file)
    entry.pack(side="left", fill="x", expand=True, padx=8)

    def choose_file() -> None:
        path = filedialog.askopenfilename(filetypes=[("VCF", "*.vcf *.vcf.gz"), ("All", "*.*")])
        if path:
            selected_file.set(path)

    ttk.Button(top, text="Выбрать", command=choose_file).pack(side="left")

    pframe = ttk.Frame(root, padding=10)
    pframe.pack(fill="x")
    ttk.Label(pframe, textvariable=stage_var).pack(anchor="w")
    pbar = ttk.Progressbar(pframe, maximum=100, variable=progress_var)
    pbar.pack(fill="x", pady=6)

    logbox = tk.Text(root, height=14, wrap="word")
    logbox.pack(fill="both", expand=True, padx=10, pady=8)

    report = tk.Text(root, height=10, wrap="word")
    report.pack(fill="both", expand=True, padx=10, pady=(0, 10))

    checkpoint = ProgressStore(CHECKPOINT_FILE)

    def gui_log(msg: str) -> None:
        logbox.insert("end", f"[{time.strftime('%H:%M:%S')}] {msg}\n")
        logbox.see("end")

    def set_stage(msg: str) -> None:
        stage_var.set(msg)
        gui_log(msg)

    def set_progress(x: float) -> None:
        progress_var.set(max(0.0, min(100.0, x * 100)))

    def run_analysis() -> None:
        path = selected_file.get().strip()
        if not path:
            messagebox.showwarning("Нет файла", "Выберите VCF файл")
            return

        def worker() -> None:
            try:
                root.after(0, lambda: set_stage("Старт анализа"))
                result = analyze_vcf(
                    Path(path),
                    checkpoint,
                    log=lambda m: root.after(0, lambda: gui_log(m)),
                    stage_cb=lambda s: root.after(0, lambda: set_stage(s)),
                    progress_cb=lambda p: root.after(0, lambda: set_progress(p)),
                )

                def show_result() -> None:
                    set_progress(1.0)
                    set_stage("Готово")
                    report.delete("1.0", "end")
                    report.insert(
                        "end",
                        json.dumps(result, ensure_ascii=False, indent=2),
                    )

                root.after(0, show_result)
            except Exception as exc:
                root.after(0, lambda e=exc: messagebox.showerror("Ошибка", str(e)))

        threading.Thread(target=worker, daemon=True).start()

    btns = ttk.Frame(root, padding=10)
    btns.pack(fill="x")
    ttk.Button(btns, text="Анализировать / Продолжить", command=run_analysis).pack(side="left")

    root.mainloop()


if __name__ == "__main__":
    main_gui()
