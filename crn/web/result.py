"""Bir işlemin çıktısı: HTML'de gösterilir, PDF'e ve indirilebilir dosyalara dönüştürülür.

Sonuçlar sunucuda saklanmaz. Her blok kendi indirme verisini (TSV, FASTA, PNG ...)
bayt olarak taşır; şablon bunları ``data:`` URI olarak sayfaya gömer.
"""
from __future__ import annotations

import base64
import io
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

from crn.cli import _cell, _fasta_text, _forward
from crn.seq import Sequence as Seq

# HTML ve PDF'te gösterilen en çok satır; indirilen TSV her zaman tamdır.
DISPLAY_ROWS = 1000
# Ekranda ve PDF'te dizi başına gösterilen en çok karakter; FASTA dosyası tamdır.
DISPLAY_CHARS = 20000


@dataclass
class Download:
    """İndirilebilir dosya: ad, MIME tipi ve içerik."""
    filename: str
    mime: str
    data: bytes

    @property
    def uri(self) -> str:
        return f"data:{self.mime};base64,{base64.b64encode(self.data).decode('ascii')}"

    @property
    def label(self) -> str:
        return self.filename.rsplit(".", 1)[-1].upper()


@dataclass
class Block:
    title: str
    downloads: List[Download] = field(default_factory=list)
    kind: str = "block"


@dataclass
class TableBlock(Block):
    columns: List[str] = field(default_factory=list)
    rows: List[List[str]] = field(default_factory=list)
    total: int = 0
    kind: str = "table"

    @property
    def truncated(self) -> bool:
        return self.total > len(self.rows)


@dataclass
class TextBlock(Block):
    text: str = ""
    kind: str = "text"


@dataclass
class FigureBlock(Block):
    png: bytes = b""
    kind: str = "figure"

    @property
    def png_uri(self) -> str:
        return f"data:image/png;base64,{base64.b64encode(self.png).decode('ascii')}"


@dataclass
class SequenceBlock(Block):
    records: List[Tuple[str, str, int]] = field(default_factory=list)  # ad, gösterilen dizi, uzunluk
    kind: str = "sequences"


@dataclass
class Result:
    title: str
    params: List[Tuple[str, str]] = field(default_factory=list)
    blocks: List[Block] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)
    pdf: Optional[Download] = None

    # --- blok üreticiler -------------------------------------------------------

    def table(self, title: str, rows: Sequence[Dict[str, Any]], filename: str) -> None:
        """Sözlük satırlarından tablo; sütunlar ilk görülme sırasındadır (CLI ile aynı)."""
        if not rows:
            self.notes.append(f"{title}: sonuç yok")
            return
        columns = list(dict.fromkeys(key for row in rows for key in row))
        cells = [[_cell(row.get(column)) for column in columns] for row in rows]
        tsv = "\n".join(["\t".join(columns)] + ["\t".join(line) for line in cells]) + "\n"
        self.blocks.append(TableBlock(
            title=title, columns=columns, rows=cells[:DISPLAY_ROWS], total=len(cells),
            downloads=[Download(f"{filename}.tsv", "text/tab-separated-values", tsv.encode("utf-8"))]))

    def vertical(self, title: str, values: Dict[str, Any], filename: str) -> None:
        """Tek kaydın alan-değer tablosu."""
        self.table(title, [{"alan": key, "değer": value} for key, value in values.items()], filename)

    def lines(self, title: str, items: Sequence[str], filename: str) -> None:
        if not items:
            self.notes.append(f"{title}: sonuç yok")
            return
        text = "".join(f"{item}\n" for item in items)
        shown = items[:DISPLAY_ROWS * 5]
        block = TextBlock(title=f"{title} ({len(items)})", text="\n".join(shown),
                          downloads=[Download(f"{filename}.txt", "text/plain", text.encode("utf-8"))])
        self.blocks.append(block)

    def text(self, title: str, text: str, filename: str) -> None:
        self.blocks.append(TextBlock(title=title, text=text, downloads=[
            Download(f"{filename}.txt", "text/plain", text.encode("utf-8"))]))

    def sequences(self, title: str, sequences: Sequence[Seq], filename: str) -> None:
        """Diziler 5'->3' okunuşunda gösterilir; FASTA indirmesi tamdır."""
        if not sequences:
            self.notes.append(f"{title}: sonuç yok")
            return
        records = []
        for seq in sequences:
            text = _forward(seq)
            records.append((seq.name or "seq", text[:DISPLAY_CHARS], len(text)))
        fasta = _fasta_text(sequences).encode("utf-8")
        self.blocks.append(SequenceBlock(title=title, records=records, downloads=[
            Download(f"{filename}.fasta", "text/x-fasta", fasta)]))

    def figure(self, title: str, fig: Any, filename: str) -> None:
        """matplotlib şeklini PNG (ekran ve PDF) ve SVG (indirme) olarak saklar ve kapatır."""
        png, svg = io.BytesIO(), io.BytesIO()
        fig.savefig(png, format="png", dpi=200, bbox_inches="tight")
        fig.savefig(svg, format="svg", bbox_inches="tight")
        import matplotlib.pyplot as plt
        plt.close(fig)
        self.blocks.append(FigureBlock(title=title, png=png.getvalue(), downloads=[
            Download(f"{filename}.png", "image/png", png.getvalue()),
            Download(f"{filename}.svg", "image/svg+xml", svg.getvalue())]))

    def file(self, title: str, download: Download) -> None:
        """Yalnızca indirilebilen dosya (ör. CRN)."""
        self.blocks.append(Block(title=title, downloads=[download]))
