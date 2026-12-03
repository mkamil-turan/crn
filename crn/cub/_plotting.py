"""CUB grafiklerinde paylaşılan matplotlib yardımcıları ve biçimler.

Biçim sabitleri (renkler, nokta/çizgi stilleri) burada tanımlıdır; böylece
tüm ``plot_*`` metotları aynı görünümü paylaşır ve tek kaynaktan değişir.
matplotlib yalnızca bir çizim istendiğinde (``axes`` çağrılınca) yüklenir.

Gen başına nokta ya da değer çizen grafikler ``groups`` alır; her grup ayrı
renkte çizilir ve gösterge (legend) grafiğin sağına konur. ``groups``:

* metin: genin features'ındaki özellik adı, ör. ``"organism"``
* sözlük: gen adı -> grup
* fonksiyon: ``Gene`` alır, grup adını döner
"""
from __future__ import annotations

from pathlib import Path
from typing import (TYPE_CHECKING, Callable, Dict, List, Mapping, Optional, Sequence,
                    Tuple, Union)

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from crn.cub.core import CUB
    from crn.gene import Gene

__all__ = ["PLOT_POINT_STYLE", "PLOT_CURVE_STYLE", "PLOT_GUIDE_STYLE", "PLOT_LABEL_SIZE",
           "PLOT_GENE_LABEL_SIZE", "PLOT_GROUP_COLORS", "Groups", "axes", "save",
           "gene_symbols", "gene_groups", "group_colors", "scatter", "histogram",
           "group_legend", "comma", "place_labels"]

PLOT_POINT_STYLE = {"s": 18, "color": "#2a6fb0", "edgecolor": "none", "alpha": 0.8, "zorder": 3}
PLOT_CURVE_STYLE = {"color": "#c0392b", "linewidth": 1.4}
PLOT_GUIDE_STYLE = {"color": "#7f7f7f", "linestyle": "--", "linewidth": 0.8}
PLOT_LABEL_SIZE = 7          # eksen yazıları (kodonlar, indeks adları)
PLOT_GENE_LABEL_SIZE = 5     # noktaların yanındaki gen sembolleri
PLOT_LEGEND_SIZE = 7
# Ayırt edilebilir renkler (Okabe-Ito + tab10); grup sayısı aşarsa başa döner.
PLOT_GROUP_COLORS = ["#0072b2", "#e69f00", "#009e73", "#d55e00", "#cc79a7", "#56b4e9",
                     "#882255", "#000000", "#8c564b", "#7f7f7f", "#bcbd22", "#17becf",
                     "#9467bd", "#ff9896"]

Groups = Union[None, str, Mapping[str, str], Callable[["Gene"], str]]


def axes(ax: Optional[Axes], figsize: Tuple[float, float] = (5, 4.5)) -> Axes:
    """Verilen ``Axes``'i, yoksa yeni bir şeklin ``Axes``'ini döner (matplotlib burada yüklenir)."""
    if ax is None:
        import matplotlib.pyplot as plt
        _, ax = plt.subplots(figsize=figsize)
    return ax


def comma(text: str) -> str:
    """Grafik yazılarında ondalık noktayı virgüle çevirir (Türkçe yazım)."""
    return text.replace(".", ",")


def _decimal_comma(figure) -> None:
    """Sayısal eksen yazılarındaki ondalık noktayı virgüle, kısa çizgiyi eksi işaretine çevirir."""
    from matplotlib.ticker import ScalarFormatter

    class _CommaFormatter(ScalarFormatter):
        def __call__(self, x, pos=None):
            return comma(super().__call__(x, pos))

    for ax in figure.axes:
        for axis in (ax.xaxis, ax.yaxis):
            if type(axis.get_major_formatter()) is ScalarFormatter:
                axis.set_major_formatter(_CommaFormatter())


def save(ax: Axes, file_name: Optional[str | Path]) -> Axes:
    """Eksen yazılarında ondalık virgül kullanır; ``file_name`` verilmişse şekli 300 dpi kaydeder."""
    _decimal_comma(ax.figure)
    if file_name is not None:
        ax.figure.savefig(file_name, dpi=300, bbox_inches="tight")
    return ax


def place_labels(ax: Axes, points: Sequence[Tuple[float, float, str]],
                 fontsize: float = PLOT_GENE_LABEL_SIZE, color: str = "#333333") -> None:
    """Noktaların yanına etiketleri birbirine ve noktalara çakışmayacak biçimde yazar.

    Her etiket için noktanın çevresindeki adaylar (sağ üst, sağ alt, sol üst, ... ve daha
    uzak halkalar) sırayla denenir; ilk çakışmasız yer seçilir. Çakışmasız yer bulunamazsa
    en az çakışan yer alınır; uzağa konan etiket ince çizgiyle noktaya bağlanır.
    """
    if not points:
        return
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    dpi_scale = fig.dpi / 72.0
    pad = 1.0 * dpi_scale
    dots = [ax.transData.transform((x, y)) for x, y, _ in points]
    r = 2.6 * dpi_scale                                   # nokta yarıçapı (piksel)
    dot_boxes = [(px - r, py - r, px + r, py + r) for px, py in dots]
    placed = []

    def overlap(a, b):
        return not (a[2] + pad <= b[0] or b[2] + pad <= a[0] or a[3] + pad <= b[1] or b[3] + pad <= a[1])

    candidates = []
    for ring, dist in enumerate((2.0, 5.0, 9.0, 14.0)):
        for dx, dy in ((1, 1), (-1, 1), (1, -1), (-1, -1), (1, 0), (-1, 0), (0, 1), (0, -1),
                       (2, 1), (-2, 1), (2, -1), (-2, -1), (1, 2), (-1, 2), (1, -2), (-1, -2)):
            candidates.append((dx * dist, dy * dist, ring))
    order = sorted(range(len(points)), key=lambda i: -sum(
        1 for j in range(len(points)) if j != i and abs(dots[i][0] - dots[j][0]) < 45 * dpi_scale
        and abs(dots[i][1] - dots[j][1]) < 20 * dpi_scale))
    axbox = ax.get_window_extent(renderer)
    for i in order:
        x, y, symbol = points[i]
        best = None
        for dx, dy, ring in candidates:
            text = ax.annotate(symbol, (x, y), xytext=(dx, dy), textcoords="offset points",
                               fontsize=fontsize, color=color,
                               ha="left" if dx >= 0 else "right",
                               va="bottom" if dy >= 0 else "top")
            box = text.get_window_extent(renderer)
            bb = (box.x0, box.y0, box.x1, box.y1)
            hits = sum(overlap(bb, o) for o in placed) + sum(
                overlap(bb, d) for k, d in enumerate(dot_boxes))
            outside = bb[0] < axbox.x0 or bb[2] > axbox.x1 or bb[1] < axbox.y0 or bb[3] > axbox.y1
            cx, cy = (bb[0] + bb[2]) / 2, (bb[1] + bb[3]) / 2
            own = (cx - dots[i][0]) ** 2 + (cy - dots[i][1]) ** 2
            foreign = any((cx - px) ** 2 + (cy - py) ** 2 < own
                          for k, (px, py) in enumerate(dots) if k != i)
            score = hits * 10 + (5 if outside else 0) + (8 if foreign else 0) + ring
            if best is None or score < best[0]:
                if best is not None:
                    best[1].remove()
                best = (score, text, bb, ring, dx, dy)
            else:
                text.remove()
            if hits == 0 and not outside:
                break
        _, text, bb, ring, dx, dy = best
        placed.append(bb)
        if ring >= 1:
            ax.annotate("", (x, y), xytext=(dx, dy), textcoords="offset points",
                        arrowprops={"arrowstyle": "-", "color": "#999999", "linewidth": 0.4,
                                    "shrinkA": 0, "shrinkB": 1})


# --- Gen sembolleri ve gruplar -------------------------------------------------------

def gene_symbols(cub: CUB, names: Sequence[str]) -> List[str]:
    """Genlerin sembolleri (features'taki ``gene_name``; yoksa genin adı)."""
    genes = {gene.name: gene for gene in cub.genes}
    return [genes[n].features.first("gene_name") or n for n in names]


def gene_groups(cub: CUB, names: Sequence[str], groups: Groups) -> Optional[List[str]]:
    """Her genin grubu; ``groups`` None ise None.

    Raises:
        ValueError: Bir genin grubu bulunamazsa.
    """
    if groups is None:
        return None
    genes = {gene.name: gene for gene in cub.genes}
    result = []
    for name in names:
        if isinstance(groups, str):
            value = genes[name].features.first(groups)
        elif isinstance(groups, Mapping):
            value = groups.get(name)
        else:
            value = groups(genes[name])
        if value in (None, ""):
            raise ValueError(f"{name}: grubu bulunamadı (groups={groups!r})")
        result.append(str(value))
    return result


def group_colors(groups: Sequence[str]) -> Dict[str, str]:
    """Gruplara ilk görünüş sırasıyla renk atar."""
    order = list(dict.fromkeys(groups))
    return {g: PLOT_GROUP_COLORS[i % len(PLOT_GROUP_COLORS)] for i, g in enumerate(order)}


def group_legend(ax: Axes, handles: Sequence, title: Optional[str] = None) -> None:
    """Grup göstergesini grafiğin sağına koyar; var olan göstergeyi korur."""
    existing = ax.get_legend()
    if existing is not None:
        ax.add_artist(existing)
    ax.legend(handles=handles, title=title, loc="upper left", bbox_to_anchor=(1.02, 1.0),
              frameon=False, fontsize=PLOT_LEGEND_SIZE, title_fontsize=PLOT_LEGEND_SIZE,
              borderaxespad=0.0)


def scatter(ax: Axes, cub: CUB, points: Sequence[Tuple[float, float, str]],
            groups: Groups = None, labels: bool = False) -> None:
    """Gen noktalarını (x, y, gen adı) çizer; gruplar renkli, etiketler sembol."""
    names = [name for _, _, name in points]
    assigned = gene_groups(cub, names, groups)
    if assigned is None:
        ax.scatter([x for x, _, _ in points], [y for _, y, _ in points], **PLOT_POINT_STYLE)
    else:
        handles = []
        for group, color in group_colors(assigned).items():
            members = [p for p, g in zip(points, assigned) if g == group]
            handles.append(ax.scatter([x for x, _, _ in members], [y for _, y, _ in members],
                                      label=group, **{**PLOT_POINT_STYLE, "color": color}))
        group_legend(ax, handles)
    if labels:
        place_labels(ax, [(x, y, symbol) for (x, y, _), symbol
                          in zip(points, gene_symbols(cub, names))])


def histogram(ax: Axes, cub: CUB, values: Sequence[Tuple[str, float]], bins,
              groups: Groups = None, **kwargs) -> None:
    """(gen adı, değer) çiftlerinin histogramı; gruplar varsa renkli ve yığılmış."""
    assigned = gene_groups(cub, [name for name, _ in values], groups)
    if assigned is None:
        ax.hist([v for _, v in values], bins=bins, color=PLOT_POINT_STYLE["color"],
                edgecolor="white", **kwargs)
        return
    colors = group_colors(assigned)
    data = [[v for (_, v), g in zip(values, assigned) if g == group] for group in colors]
    ax.hist(data, bins=bins, stacked=True, color=list(colors.values()), label=list(colors),
            edgecolor="white", linewidth=0.4, **kwargs)
    import matplotlib.patches as mpatches
    group_legend(ax, [mpatches.Patch(color=c, label=g) for g, c in colors.items()])
