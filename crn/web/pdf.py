"""``Result`` nesnesini PDF'e dönüştürür (reportlab).

Türkçe karakterler (ş, ğ, ı, İ) reportlab'in yerleşik Helvetica yazı tipinde yoktur;
matplotlib ile gelen DejaVu Sans kaydedilerek kullanılır, böylece ek bir yazı tipi
dosyası gerekmez.
"""
from __future__ import annotations

import io
from datetime import datetime
from importlib import metadata
from pathlib import Path
from typing import List, Sequence
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (Image, KeepTogether, LongTable, Paragraph, Preformatted,
                                SimpleDocTemplate, Spacer, TableStyle)

from crn.web.result import (DISPLAY_CHARS, Block, FigureBlock, Result, SequenceBlock,
                            TableBlock, TextBlock)

PAGE = landscape(A4)
MARGIN = 12 * mm
FONT, FONT_BOLD, FONT_MONO = "DejaVuSans", "DejaVuSans-Bold", "DejaVuSansMono"
_registered = False


def _register_fonts() -> None:
    global _registered
    if _registered:
        return
    import matplotlib
    folder = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
    for name in (FONT, FONT_BOLD, FONT_MONO):
        pdfmetrics.registerFont(TTFont(name, str(folder / f"{name}.ttf")))
    pdfmetrics.registerFontFamily(FONT, normal=FONT, bold=FONT_BOLD, italic=FONT, boldItalic=FONT_BOLD)
    _registered = True


def _styles():
    base = getSampleStyleSheet()
    return {
        "title": ParagraphStyle("t", parent=base["Title"], fontName=FONT_BOLD, fontSize=16, alignment=0),
        "h2": ParagraphStyle("h2", parent=base["Heading2"], fontName=FONT_BOLD, fontSize=11.5,
                             spaceBefore=8, spaceAfter=4),
        "body": ParagraphStyle("b", parent=base["BodyText"], fontName=FONT, fontSize=8.5, leading=11),
        "small": ParagraphStyle("s", parent=base["BodyText"], fontName=FONT, fontSize=7, leading=8.5,
                                textColor=colors.HexColor("#555555")),
        "cell": ParagraphStyle("c", fontName=FONT, fontSize=6.5, leading=8),
        "head": ParagraphStyle("h", fontName=FONT_BOLD, fontSize=6.5, leading=8),
        "warn": ParagraphStyle("w", parent=base["BodyText"], fontName=FONT, fontSize=8,
                               textColor=colors.HexColor("#8a5300")),
        "mono": ParagraphStyle("m", fontName=FONT_MONO, fontSize=6.5, leading=8),
    }


# Bir sayfaya sığan en çok sütun; daha genişi parçalara bölünür.
MAX_COLUMNS = 10


def column_chunks(columns: Sequence[str], max_columns: int = MAX_COLUMNS) -> List[List[int]]:
    """Geniş bir tablonun sütun indekslerini PDF sayfasına sığan parçalara böler.

    Döndürülen her liste ayrı bir tablo olarak alt alta çizilir. Örneğin
    ``cub.table()`` 40'tan fazla sütun üretir; tek tabloda hücreler okunamaz
    hâle gelir.

    Args:
        columns: Sütun adları (ilk sütun genellikle satırın kimliğidir: gen, kodon, ad).
        max_columns: Bir parçadaki en çok sütun.

    Returns:
        Sütun indeksi listeleri, ör. ``[[0, 1, 2], [0, 3, 4]]``.
    """
    if len(columns) <= max_columns:
        return [list(range(len(columns)))]
    step = max_columns - 1          # ilk sütun (kimlik) her parçada yinelenir
    return [[0] + list(range(i, min(i + step, len(columns)))) for i in range(1, len(columns), step)]


# PDF hücresindeki en çok karakter: tek bir uzun hücre satırı sayfadan uzun yapamasın.
MAX_CELL_CHARS = 200


def _clip(text: str) -> str:
    return escape(text if len(text) <= MAX_CELL_CHARS else text[:MAX_CELL_CHARS] + " …")


def _table(block: TableBlock, styles) -> List:
    flow: List = []
    width = PAGE[0] - 2 * MARGIN
    for chunk in column_chunks(block.columns):
        data = [[Paragraph(escape(block.columns[i]), styles["head"]) for i in chunk]]
        data += [[Paragraph(_clip(row[i]), styles["cell"]) for i in chunk] for row in block.rows]
        table = LongTable(data, colWidths=[width / len(chunk)] * len(chunk), repeatRows=1)
        table.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e9eef5")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f7f7f7")]),
            ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#c8c8c8")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5),
        ]))
        flow += [table, Spacer(1, 4)]
    if block.truncated:
        flow.append(Paragraph(f"İlk {len(block.rows)} satır gösterildi (toplam {block.total}); "
                              f"tamamı TSV dosyasındadır.", styles["small"]))
    return flow


def _figure(block: FigureBlock) -> Image:
    reader = ImageReader(io.BytesIO(block.png))
    w, h = reader.getSize()
    w, h = w * 72 / 200, h * 72 / 200  # 200 dpi PNG'nin doğal boyutu (punto)
    max_w, max_h = PAGE[0] - 2 * MARGIN, PAGE[1] - 2 * MARGIN - 20 * mm
    scale = min(max_w / w, max_h / h, 1.3)
    return Image(io.BytesIO(block.png), width=w * scale, height=h * scale)


def _sequences(block: SequenceBlock, styles) -> List:
    flow: List = []
    for name, text, length in block.records:
        lines = [text[i:i + 120] for i in range(0, len(text), 120)]
        flow.append(Paragraph(f"<b>&gt;{escape(name)}</b> ({length} karakter)", styles["body"]))
        flow.append(Preformatted("\n".join(lines), styles["mono"]))
        if length > DISPLAY_CHARS:
            flow.append(Paragraph(f"İlk {DISPLAY_CHARS} karakter gösterildi; tamamı FASTA dosyasındadır.",
                                  styles["small"]))
        flow.append(Spacer(1, 4))
    return flow


def _block(block: Block, styles) -> List:
    header = Paragraph(escape(block.title), styles["h2"])
    if isinstance(block, TableBlock):
        return [header] + _table(block, styles)
    if isinstance(block, FigureBlock):
        return [KeepTogether([header, _figure(block)])]
    if isinstance(block, SequenceBlock):
        return [header] + _sequences(block, styles)
    if isinstance(block, TextBlock):
        return [header, Preformatted(block.text, styles["mono"])]
    names = ", ".join(d.filename for d in block.downloads)
    return [header, Paragraph(f"İndirilebilir dosya: {escape(names)} (PDF'e gömülmez)", styles["small"])]


def render(result: Result) -> bytes:
    """Sonucu yatay A4 PDF'e çevirir: başlık, parametreler, uyarılar, bloklar."""
    _register_fonts()
    styles = _styles()
    try:
        version = metadata.version("crn")
    except metadata.PackageNotFoundError:
        version = "bilinmiyor"
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M")
    flow: List = [Paragraph(escape(result.title), styles["title"]),
                  Paragraph(f"crn {version} · {stamp}", styles["small"]), Spacer(1, 6)]
    if result.params:
        flow.append(Paragraph("Parametreler", styles["h2"]))
        data = [[Paragraph(escape(k), styles["head"]), Paragraph(escape(v), styles["cell"])]
                for k, v in result.params]
        table = LongTable(data, colWidths=[60 * mm, PAGE[0] - 2 * MARGIN - 60 * mm])
        table.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#c8c8c8")),
                                   ("VALIGN", (0, 0), (-1, -1), "TOP")]))
        flow.append(table)
    for note in result.notes:
        flow.append(Paragraph(escape(note), styles["body"]))
    for warning in result.warnings:
        flow.append(Paragraph("Uyarı: " + escape(warning), styles["warn"]))
    for block in result.blocks:
        flow += _block(block, styles)

    buffer = io.BytesIO()

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont(FONT, 7)
        canvas.setFillColor(colors.HexColor("#777777"))
        canvas.drawRightString(PAGE[0] - MARGIN, 7 * mm, f"{result.title} · sayfa {doc.page}")
        canvas.restoreState()

    doc = SimpleDocTemplate(buffer, pagesize=PAGE, leftMargin=MARGIN, rightMargin=MARGIN,
                            topMargin=MARGIN, bottomMargin=MARGIN + 4 * mm, title=result.title,
                            author="crn")
    doc.build(flow, onFirstPage=footer, onLaterPages=footer)
    return buffer.getvalue()
