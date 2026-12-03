"""Web arayüzünün işlemleri: her ``crn`` komutunun form alanları ve çalıştırıcısı.

Çalıştırıcılar ``crn.cli`` içindeki girdi çözücü yardımcıları (gen listesi, referans
setleri, süzgeçler) bir ``SimpleNamespace`` ile çağırır; böylece web arayüzü komut
satırıyla aynı kuralları izler ve hesaplar kütüphane sınıflarında kalır.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Callable, Dict, List, Optional

from crn import cli
from crn.fetch import clinvar as clinvar_module
from crn.fetch._store import DEFAULT_SYS_DIR, parse_taxid
from crn.seq import NucleicAcid, PRT, RNA
from crn.web.forms import Field, pairs
from crn.web.result import Download, Result


@dataclass
class Operation:
    id: str
    group: str
    title: str
    summary: str
    fields: List[Field]
    run: Callable[[Dict[str, Any], Path], Result]
    slow: bool = False


GROUPS = {
    "seq": "Dizi işlemleri",
    "data": "Veri erişimi",
    "cub": "Kodon kullanımı",
    "hpo": "HPO",
    "clinvar": "ClinVar",
    "hgnc": "HGNC",
    "system": "Veri deposu",
}

# --- yardımcılar -------------------------------------------------------------------

_DEFAULTS = dict(sys_dir=None, quiet=True, debug=False, genetic_code="standard", source="ncbi",
                 organism="human", release=None, canonical=False, type=None, raw=False,
                 reference=None, background=None, host=None, genome=None, trna=None,
                 exclude=None, disease=None, min_frequency=None, association=None, evidence=None,
                 onset=None, inheritance=None, no_descendants=False, assembly="GRCh38",
                 condition=None, significance=None, min_stars=None, origin=None, effect=None,
                 chromosome=None, start=None, end=None, max_genes=1)


def _args(values: Dict[str, Any], **extra: Any) -> SimpleNamespace:
    """CLI yardımcılarının beklediği ``argparse.Namespace`` yerine geçen nesne."""
    merged = {**_DEFAULTS, **{k: v for k, v in values.items() if v is not None}, **extra}
    return SimpleNamespace(**merged)


def _words(text: Optional[str]) -> List[str]:
    """Virgül, boşluk ya da satırla ayrılmış öğeler."""
    return (text or "").replace(",", " ").split()


def _lines(text: Optional[str]) -> List[str]:
    """Satır başına bir öğe (boşluk içerebilen terimler ve hastalık adları için)."""
    return [line.strip() for line in (text or "").splitlines() if line.strip()]


def _list_or_none(text: Optional[str]) -> Optional[List[str]]:
    items = [item.strip() for item in (text or "").split(",") if item.strip()]
    return items or None


def _gene_specs(text: Optional[str], upload: Optional[str], what: str = "Gen listesi") -> List[str]:
    """``cli._load_genes`` girdileri: sembol listesi ve/veya yüklenen dosya."""
    specs = []
    symbols = _words(text)
    if symbols:
        specs.append(",".join(symbols))
    if upload:
        specs.append(upload)
    if not specs:
        raise ValueError(f"{what}: gen sembolü yazın ya da .crn / metin dosyası yükleyin")
    return specs


def _sequence_inputs(values: Dict[str, Any], folder: Path) -> List[str]:
    """Metin kutusu ve dosya girdilerini ``cli._read_sequences`` girdilerine çevirir."""
    specs = []
    text = values.get("sequence")
    if text:
        if text.lstrip().startswith(">"):
            path = folder / "girdi.fa"
            path.write_text(text + "\n", encoding="utf-8")
            specs.append(str(path))
        else:
            specs.append("".join(text.split()).upper())
    if values.get("sequence_file"):
        specs.append(values["sequence_file"])
    if not specs:
        raise ValueError("Dizi yazın ya da FASTA / .crn dosyası yükleyin")
    return specs


def _sequences(values: Dict[str, Any], folder: Path, default_kind: str):
    args = _args(values, inputs=_sequence_inputs(values, folder))
    return cli._sequences(args, default_kind)


def _crn_download(items: List[Any], filename: str, folder: Path) -> Download:
    path = folder / filename
    if len(items) == 1:
        items[0].to_crn(path)
    else:
        cli.write_crn_list(items, path)
    return Download(filename, "application/octet-stream", path.read_bytes())


def _trna_files() -> List[str]:
    folder = DEFAULT_SYS_DIR / "gtrnadb"
    return sorted(p.name for p in folder.glob("*.fa")) if folder.is_dir() else []


def _trna_path(values: Dict[str, Any]) -> Optional[str]:
    if values.get("trna_file"):
        return values["trna_file"]
    if values.get("trna_local"):
        return str(DEFAULT_SYS_DIR / "gtrnadb" / values["trna_local"])
    return None


# --- ortak alan kümeleri -------------------------------------------------------------

GENETIC_CODE = Field("genetic_code", "Genetik kod", "select", "standard",
                     [("standard", "Standart (NCBI 1)"), ("mito", "Omurgalı mitokondriyal (NCBI 2)")],
                     width=6)


def _sequence_fields(default_type: str = "") -> List[Field]:
    return [
        Field("sequence", "Dizi", "textarea", help="Yalın dizi ya da FASTA (birden çok kayıt olabilir)",
              placeholder=">ornek\nATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", group="Girdi"),
        Field("sequence_file", "ya da dosya yükleyin", "file", accept=".fa,.fasta,.fna,.faa,.txt,.crn",
              help="FASTA ya da .crn", width=6, group="Girdi"),
        Field("type", "Dizi tipi", "select", default_type,
              [("", "Otomatik"), ("dna", "DNA"), ("rna", "RNA"), ("protein", "Protein")],
              width=6, group="Girdi"),
    ]


def _source_fields(group: str = "Veri kaynağı") -> List[Field]:
    return [
        Field("source", "Kaynak", "select", "ncbi", [("ncbi", "NCBI RefSeq"), ("gencode", "GENCODE")],
              width=3, group=group),
        Field("organism", "Organizma", "text", "human", width=3, group=group,
              help="human, mouse, rat, zebrafish, fruit_fly, worm ya da NCBI taxid"),
        Field("release", "GENCODE sürümü", "text", width=3, group=group, placeholder="ör. v50"),
        Field("canonical", "Yalnızca ana transkript (GENCODE)", "check", width=3, group=group),
    ]


def _gene_fields(prefix: str = "genes", label: str = "Genler", group: str = "Genler") -> List[Field]:
    return [
        Field(prefix, label, "textarea", group=group, placeholder="MEFV, RPL3, RPS6",
              help="Gen sembolleri; virgül, boşluk ya da satırla ayrılmış"),
        Field(f"{prefix}_file", "ya da dosya yükleyin", "file", accept=".crn,.txt", group=group,
              help=".crn gen dosyası ya da satır başına bir sembol içeren metin"),
    ]


_RIBOSOMAL_NAME = r"^RP[LS]\d+[AXYL]?\d*$"


def _ribosomal_symbols(organism: Optional[str]) -> List[str]:
    """GENCODE'daki ribozomal protein (RPL/RPS) gen sembolleri; yalnızca insan için.

    GENCODE verisi yerelde hazır değilse 1,3 GB indirmek yerine hata verir.
    """
    if (organism or "human").lower() not in ("human", "homo_sapiens", "9606"):
        raise ValueError("Ribozomal genleri otomatik alma yalnızca insan için kullanılabilir; "
                         "diğer organizmalarda referans setini kendiniz yazın")
    from crn.fetch import Gencode
    source = Gencode(species="human", verbose=False)
    if not source.is_ready():
        raise ValueError("GENCODE verisi hazır değil; ribozomal genleri almak için önce "
                         "Veri deposunu hazırla sayfasından GENCODE'u hazırlayın")
    rows = source.genes(gene_type="protein_coding", name=_RIBOSOMAL_NAME)
    return sorted({row["gene_name"] for row in rows})


_REFERENCE_SETS = (("reference", "Yüksek ifadeli set (Fop, CAI, CBI)"),
                   ("background", "Düşük ifadeli set (χ² optimal kodonlar)"),
                   ("host", "Konak seti (RCDI)"),
                   ("genome", "Genom seti (CPB)"))


def _reference_fields() -> List[Field]:
    group = "Referans setleri (isteğe bağlı)"
    trna = [("", "Yok")] + pairs(*_trna_files())
    fields: List[Field] = [
        Field("reference_auto", "Yüksek ifadeli set: ribozomal genleri otomatik al (GENCODE, RPL/RPS)", "check",
              width=12, group=group,
              help="İşaretlenirse yüksek ifadeli sete insan ribozomal protein genleri eklenir; "
                   "aşağıya yazdığınız ya da yüklediğiniz genler bunlara katılır"),
    ]
    for name, label in _REFERENCE_SETS:
        fields.append(Field(name, label, "textarea", width=6, group=group,
                            placeholder="RPL3, RPL4, RPS3, EEF1A1" if name == "reference" else "",
                            help="Gen sembolleri; uzun listeler için dosya yükleyin"))
        fields.append(Field(f"{name}_file", "ya da dosya yükleyin", "file", accept=".crn,.txt", width=6,
                            group=group, help=".crn gen dosyası ya da satır başına bir sembol içeren metin"))
    return fields + [
        Field("trna_local", "tRNA dosyası (tAI) — yerel GtRNAdb", "select", "", trna, width=6, group=group),
        Field("trna_file", "ya da GtRNAdb FASTA yükleyin", "file", accept=".fa,.fasta", width=6, group=group),
    ]


def _reference_args(values: Dict[str, Any]) -> Dict[str, Any]:
    """Her referans seti için yazılan semboller ve yüklenen dosya, ``cli._reference_sets`` girdisi."""
    refs: Dict[str, Any] = {}
    for key, _ in _REFERENCE_SETS:
        specs = []
        symbols = _words(values.get(key))
        if key == "reference" and values.get("reference_auto"):
            auto = _ribosomal_symbols(values.get("organism"))
            symbols = auto + [symbol for symbol in symbols if symbol not in auto]
        if symbols:
            specs.append(",".join(symbols))
        if values.get(f"{key}_file"):
            specs.append(values[f"{key}_file"])
        refs[key] = specs or None
    return {**refs, "trna": _trna_path(values)}


def _hpo_filter_fields() -> List[Field]:
    group = "HPO süzgeçleri"
    return [
        Field("release", "HPO sürümü", "text", width=3, group=group, placeholder="ör. v2026-09-01"),
        Field("disease", "Hastalık adı ya da kimliği", "text", width=3, group=group),
        Field("min_frequency", "En küçük sıklık (0-1)", "float", width=3, group=group,
              help="Sıklığı bilinmeyen satırları da eler"),
        Field("association", "İlişki türü", "text", width=3, group=group, placeholder="MENDELIAN",
              help="Virgülle birden çok"),
        Field("evidence", "Kanıt kodu", "text", width=3, group=group, placeholder="PCS, TAS"),
        Field("onset", "Başlangıç yaşı terimi", "text", width=3, group=group),
        Field("inheritance", "Kalıtım terimi", "text", width=3, group=group),
        Field("no_descendants", "Alt terimleri katma", "check", width=3, group=group),
        Field("exclude", "Dışlanacak terimler", "textarea", group=group, help="Satır başına bir terim"),
    ]


def _hpo_args(values: Dict[str, Any], **extra: Any) -> SimpleNamespace:
    return _args(values, exclude=_lines(values.get("exclude")) or None,
                 association=_list_or_none(values.get("association")),
                 evidence=_list_or_none(values.get("evidence")), **extra)


def _clinvar_filter_fields() -> List[Field]:
    group = "ClinVar süzgeçleri"
    return [
        Field("release", "Arşiv ayı", "text", width=3, group=group, placeholder="ör. 2026-11"),
        Field("assembly", "Derleme", "select", "GRCh38", pairs(*clinvar_module.ASSEMBLIES), width=3, group=group),
        Field("min_stars", "En az inceleme yıldızı", "select", "",
              [("", "Hepsi")] + [(str(i), f"{i} ★") for i in range(5)], width=3, group=group),
        Field("max_genes", "En çok gen sayısı (0 sınırsız)", "int", 1, width=3, group=group),
        Field("significance", "Klinik anlam", "multi", [], pairs(*clinvar_module.SIGNIFICANCES), group=group),
        Field("effect", "Protein etkisi", "multi", [], pairs(*clinvar_module.EFFECTS), group=group),
        Field("type", "Varyant tipi", "text", width=4, group=group, placeholder="single nucleotide variant",
              help="Virgülle birden çok"),
        Field("origin", "Köken", "text", width=4, group=group, placeholder="germline, somatic"),
        Field("chromosome", "Kromozom", "text", width=4, group=group),
        Field("start", "Başlangıç", "int", width=6, group=group),
        Field("end", "Bitiş", "int", width=6, group=group),
        Field("condition", "Hastalık (ad parçası ya da kimlik)", "textarea", group=group,
              placeholder="OMIM:249100", help="Satır başına bir koşul"),
    ]


def _clinvar_args(values: Dict[str, Any], **extra: Any) -> SimpleNamespace:
    stars = values.get("min_stars")
    return _args(values, condition=_lines(values.get("condition")) or None,
                 significance=values.get("significance") or None,
                 effect=values.get("effect") or None,
                 type=_list_or_none(values.get("type")), origin=_list_or_none(values.get("origin")),
                 min_stars=int(stars) if stars not in (None, "") else None,
                 max_genes=values.get("max_genes") if values.get("max_genes") is not None else 1,
                 **extra)


def _pack_fields(example: str) -> List[Field]:
    group = "Gruplar"
    return [
        Field("groups", "Gruplar (AD=DEĞER)", "textarea", required=True, group=group,
              placeholder=example, help="Satır başına bir grup; GENCODE verisi gerekir"),
        Field("key", "Grup anahtarı", "text", "group", width=6, group=group),
        Field("overlap", "İki gruba giren gen", "select", "exclude",
              [("exclude", "Hepsinden çıkar"), ("first", "İlk grupta kalsın"), ("error", "Hata ver")],
              width=6, group=group),
    ]


def _pack_result(result: Result, report: Dict[str, Any], path: Path) -> None:
    result.table("Gruplar", [{"grup": k, "gen": v} for k, v in report["groups"].items()], "gruplar")
    if report["overlap"]:
        result.lines("Gruplar arası çakışan genler", sorted(report["overlap"]), "cakisan")
    if report["skipped"]:
        result.table("Atlanan genler", [{"gen": k, "neden": v} for k, v in report["skipped"].items()],
                     "atlanan")
    result.file("CRN gen listesi (Diferansiyel kodon sayfasında yüklenebilir)",
                Download(path.name, "application/octet-stream", path.read_bytes()))


# --- dizi işlemleri ------------------------------------------------------------------

def _seq_info(values, folder):
    result = Result("Dizi bilgisi")
    rows = []
    for seq in _sequences(values, folder, "auto"):
        text = seq.seq
        gc = (text.count("G") + text.count("C")) / len(text) * 100 if text else 0.0
        rows.append({"ad": seq.name, "tip": seq.molecule.name, "uzunluk": len(text),
                     "gc_yuzde": gc if isinstance(seq, NucleicAcid) else None})
    result.table("Diziler", rows, "dizi_bilgisi")
    return result


def _seq_revcomp(values, folder):
    result = Result("Ters tümleyici")
    result.sequences("Ters tümleyiciler (5'→3')",
                     [s.reverse_complement() for s in _sequences(values, folder, "nucleic")], "revcomp")
    return result


def _seq_transcribe(values, folder):
    result = Result("Transkripsiyon")
    template = values.get("strand") == "template"
    result.sequences("RNA", [s.transcription(template=template)
                             for s in _sequences(values, folder, "dna")], "rna")
    return result


def _seq_reverse_transcribe(values, folder):
    result = Result("Ters transkripsiyon")
    result.sequences("cDNA", [s.reverse_transcription() for s in _sequences(values, folder, "rna")],
                     "cdna")
    return result


def _seq_translate(values, folder):
    result = Result("Çeviri")
    code = cli.GENETIC_CODES[values["genetic_code"]]
    proteins = []
    for seq in _sequences(values, folder, "nucleic"):
        if isinstance(seq, PRT):
            raise ValueError(f"{seq.name}: protein çevrilemez")
        rna = seq if isinstance(seq, RNA) else seq.transcription(template=False)
        proteins.append(rna.translation(code))
    result.sequences("Proteinler", proteins, "protein")
    return result


def _seq_orfs(values, folder):
    result = Result("ORF taraması")
    code = cli.GENETIC_CODES[values["genetic_code"]]
    min_length = values.get("min_length")
    orfs = []
    for seq in _sequences(values, folder, "dna"):
        orfs += seq.find_orfs(-1 if min_length is None else min_length, code,
                              values.get("alternative_starts"))
    result.table("ORF koordinatları", [
        {"ad": orf.name, "başlangıç": orf.features.first("orf_start"),
         "bitiş": orf.features.first("orf_end"), "zincir": orf.features.first("orf_strand"),
         "çerçeve": orf.features.first("orf_frame"), "uzunluk": len(orf.seq)} for orf in orfs], "orfs")
    if values.get("with_sequences"):
        result.sequences("ORF dizileri", orfs, "orfs")
    return result


# --- veri erişimi --------------------------------------------------------------------

def _gene(values, folder):
    args = _args(values)
    symbols = _words(values.get("symbols"))
    if not symbols:
        raise ValueError("En az bir gen sembolü gerekli")
    result = Result("Gen")
    source = cli._source(args)
    genes = [cli._fetch_gene(source, symbol, args) for symbol in symbols]
    if values.get("isoforms"):
        code = cli.GENETIC_CODES[values["genetic_code"]]
        genes = [isoform for gene in genes for isoform in gene.isoforms(genetic_code=code)]
    rows = []
    for gene in genes:
        if gene.dna is not None:
            rows.append({"gen": gene.name, "tür": "dna", "kimlik": gene.dna.name, "uzunluk": len(gene.dna.seq)})
        rows += [{"gen": gene.name, "tür": "rna", "kimlik": key, "uzunluk": len(rna.seq)}
                 for key, rna in gene.transcripts.items()]
        rows += [{"gen": gene.name, "tür": "protein", "kimlik": key, "uzunluk": len(prt.seq)}
                 for key, prt in gene.proteins.items()]
    result.table("Gen özeti", rows, "gen_ozeti")
    for kind in values.get("fasta") or []:
        result.sequences(f"Diziler: {kind}", [s for g in genes for s in cli._gene_sequences(g, kind)],
                         f"{'_'.join(symbols[:3])}_{kind}")
    if genes:
        result.file("CRN gen dosyası (CUB ve diferansiyel sayfalarında yüklenebilir)",
                    _crn_download(genes, f"{'_'.join(symbols[:3])}.crn", folder))
    return result


def _get(values, folder):
    args = _args(values)
    ids = _words(values.get("ids"))
    if not ids:
        raise ValueError("En az bir kimlik gerekli")
    source = cli._source(args)
    kind = values["kind"]
    fetch = {"dna": source.dna, "rna": source.rna, "protein": source.protein}[kind]
    result = Result("Kayıt indirme")
    result.sequences(f"Kayıtlar ({kind})", [fetch(identifier) for identifier in ids], f"kayitlar_{kind}")
    return result


def _region(values, folder):
    args = _args(values)
    start, end = values.get("start"), values.get("end")
    if start is None or end is None:
        raise ValueError("Başlangıç ve bitiş gerekli")
    region = cli._source(args).region(values["accession"], start, end, values.get("strand") or "+")
    result = Result("Genomik bölge")
    result.sequences("Bölge", [region], f"{values['accession']}_{start}_{end}")
    return result


def _taxonomy(values, folder):
    args = _args(values, organism="human")
    source = cli._ncbi(args)
    rows = []
    result = Result("Taksonomi")
    for query in _lines(values.get("queries")):
        found = [source.taxonomy(query)] if parse_taxid(query) else source.find_taxid(query, values.get("limit") or 10)
        if not found:
            result.warnings.append(f"'{query}' NCBI Taxonomy'de bulunamadı")
        rows += [{"sorgu": query, **record} for record in found]
    if not rows:
        raise ValueError("Hiçbir organizma bulunamadı")
    result.table("Organizmalar", rows, "taksonomi")
    return result


# --- kodon kullanımı -----------------------------------------------------------------

def _cub_table(values, folder):
    from crn.cub import summary_table
    args = _args(values, **_reference_args(values))
    cub = cli._cub(_gene_specs(values.get("genes"), values.get("genes_file")), args)
    references = cli._reference_sets(args)
    rows = summary_table(cub, kingdom=values.get("kingdom") or "eukaryote",
                         protein=False, **references)
    result = Result("Kodon kullanımı ölçüm tablosu")
    result.notes.append(f"{len(cub.genes)} izoform hesaplandı")
    result.table("Gen başına ölçümler", rows, "cub_tablo")
    if values.get("correlations") and len(cub.genes) > 2:
        from crn.cub import plot_correlations
        ax = plot_correlations(cub, protein=False, **references)
        result.figure("Ölçümler arası korelasyon", ax.figure, "korelasyon")
    return result


def _cub_codons(values, folder):
    from crn.cub import Synonymous
    args = _args(values)
    cub = cli._cub(_gene_specs(values.get("genes"), values.get("genes_file")), args)
    gene = values.get("gene")
    counts = cub.codon_counts(gene)
    per_thousand = cub.codon_per_thousand(gene)
    synonymous = Synonymous(cub)
    rscu = synonymous.rscu(gene)
    result = Result("Kodon tablosu")
    result.notes.append("İzoformlar: " + ", ".join(cub.names))
    result.table(f"Kodonlar ({gene or 'tüm genler birlikte'})", [
        {"kodon": codon, "amino_asit": cub.genetic_code.table[codon], "sayı": count,
         "binde": per_thousand.get(codon), "rscu": rscu.get(codon)} for codon, count in counts.items()],
        "kodonlar")
    if values.get("plot"):
        ax = synonymous.plot_rscu(gene)
        result.figure("RSCU", ax.figure, "rscu")
    return result


PLOT_KINDS = [("enc", "ENC – GC3s"), ("enc-ratio", "ENC oranı dağılımı"), ("neutrality", "Nötrallik (GC12 – GC3)"),
              ("pr2", "PR2"), ("rscu", "RSCU çubuk grafiği"), ("rscu-heatmap", "RSCU ısı haritası"),
              ("cai", "CAI dağılımı"), ("coa", "Uyum çözümlemesi (COA)"), ("correlations", "Ölçüm korelasyonları")]


def _cub_plot(values, folder):
    from crn.cub import (Adaptation, CorrespondenceAnalysis, EffectiveCodons, Synonymous,
                         plot_correlations)
    kinds = values.get("kinds") or []
    if not kinds:
        raise ValueError("En az bir grafik türü seçin")
    args = _args(values, **_reference_args(values))
    cub = cli._cub(_gene_specs(values.get("genes"), values.get("genes_file")), args)
    references = cli._reference_sets(args)
    labels, gene = values.get("labels"), values.get("gene")
    result = Result("Kodon kullanımı grafikleri")
    result.notes.append("İzoformlar: " + ", ".join(cub.names))
    names = dict(PLOT_KINDS)
    for kind in kinds:
        try:
            if kind in ("enc", "enc-ratio", "neutrality", "pr2"):
                effective = EffectiveCodons(cub)
                ax = {"enc": lambda: effective.plot_enc(labels=labels),
                      "enc-ratio": lambda: effective.plot_enc_ratio(),
                      "neutrality": lambda: effective.plot_neutrality(labels=labels),
                      "pr2": lambda: effective.plot_pr2(labels=labels)}[kind]()
            elif kind == "rscu":
                ax = Synonymous(cub).plot_rscu(gene)
            elif kind == "rscu-heatmap":
                ax = Synonymous(cub).plot_rscu_heatmap()
            elif kind == "cai":
                ax = Adaptation(cub, reference=references.get("reference")).plot_cai()
            elif kind == "coa":
                ax = CorrespondenceAnalysis(cub).plot_coa(labels=labels)
            else:
                ax = plot_correlations(cub, protein=False, **references)
        except (KeyError, ValueError, ZeroDivisionError) as error:
            # Bir grafiğin çizilememesi (ör. tek genle COA) diğerlerini durdurmaz.
            result.warnings.append(f"{names[kind]} çizilemedi: {error}")
            import matplotlib.pyplot as plt
            plt.close("all")
            continue
        result.figure(names[kind], ax.figure, kind)
    return result


DCO_REPORTS = [("robust", "Sağlam: Fisher + permütasyon (önerilen)"), ("fisher", "Fisher tablosu (tüm kodonlar)"),
               ("significant", "Fisher'da anlamlı kodonlar"), ("permutation", "Permütasyon testi"),
               ("levels", "Düzeylerin karşılaştırılması"), ("interpret", "Yorum metni")]


def _dco(values, folder):
    from crn.cub import CUB, DifferentialCodonUsage
    args = _args(values)
    code = cli.GENETIC_CODES[values["genetic_code"]]
    name_a, name_b = values.get("name_a") or "A", values.get("name_b") or "B"
    if values.get("pack_file"):
        if not values.get("name_a") or not values.get("name_b"):
            raise ValueError("Paket dosyasıyla A ve B grup adları gerekli")
        dcu = DifferentialCodonUsage.from_crn(values["pack_file"], name_a, name_b,
                                              key=values.get("key") or "group", genetic_code=code)
    else:
        group_a = cli._load_genes(_gene_specs(values.get("group_a"), values.get("group_a_file"), "A grubu"), args)
        group_b = cli._load_genes(_gene_specs(values.get("group_b"), values.get("group_b_file"), "B grubu"), args)
        dcu = DifferentialCodonUsage(CUB(group_a, genetic_code=code), CUB(group_b, genetic_code=code),
                                     name_a=name_a, name_b=name_b)
    level, fdr = values.get("level") or "family", values.get("fdr") or 0.05
    permutations, seed = values.get("permutations") or 5000, values.get("seed") or 0
    min_log2_or = values.get("min_log2_or") or 0.0
    report = values.get("report") or "robust"
    result = Result("Diferansiyel kodon kullanımı")
    result.notes.append(repr(dcu))
    if report == "interpret":
        result.text("Yorum", dcu.interpret(q=fdr, permutations=permutations, seed=seed), "yorum")
    else:
        rows = {
            "robust": lambda: dcu.robust(level, fdr, min_log2_or, permutations, seed),
            "fisher": lambda: dcu.table(level, fdr),
            "significant": lambda: dcu.significant(level, fdr, min_log2_or),
            "permutation": lambda: dcu.permutation(level, fdr, permutations, seed),
            "levels": lambda: dcu.compare_levels(fdr, permutations, seed),
        }[report]()
        result.table(dict(DCO_REPORTS)[report], rows, f"dco_{report}")
    if values.get("volcano"):
        ax = dcu.plot_volcano(level, fdr)
        result.figure("Yanardağ grafiği (Fisher)", ax.figure, "volkan")
    return result


# --- HPO -------------------------------------------------------------------------------

def _hpo_source(args):
    from crn.fetch import Hpo
    source = Hpo(release=args.release, sys_dir=args.sys_dir, verbose=False)
    if not source.is_ready():
        raise ValueError("HPO verisi hazır değil; Veri deposu sayfasından hazırlayın")
    return source


def _hpo_search(values, folder):
    result = Result("HPO terim arama")
    rows = _hpo_source(_args(values)).search(values["text"], limit=values.get("limit"))
    result.table("Terimler", rows, "hpo_terimler")
    return result


def _hpo_terms(values) -> List[str]:
    terms = _lines(values.get("terms"))
    if not terms:
        raise ValueError("En az bir terim gerekli")
    return terms


def _hpo_genes(values, folder):
    args = _hpo_args(values)
    result = Result("HPO: terime bağlı genler")
    result.table("Genler", _hpo_source(args).genes(_hpo_terms(values), **cli._hpo_filters(args)), "hpo_genler")
    return result


def _hpo_symbols(values, folder):
    args = _hpo_args(values)
    result = Result("HPO: gen sembolleri")
    result.lines("Semboller", _hpo_source(args).symbols(_hpo_terms(values), **cli._hpo_filters(args)),
                 "hpo_semboller")
    return result


def _hpo_phenotypes(values, folder):
    args = _hpo_args(values)
    result = Result("HPO: genin fenotipleri")
    result.table("Fenotipler", _hpo_source(args).phenotypes(values["gene"], **cli._hpo_filters(args)),
                 "hpo_fenotipler")
    return result


def _hpo_diseases(values, folder):
    args = _hpo_args(values)
    result = Result("HPO: hastalık arama")
    result.table("Hastalıklar", _hpo_source(args).diseases(values["name"], **cli._hpo_filters(args)),
                 "hpo_hastaliklar")
    return result


def _hpo_summary(values, folder):
    result = Result("HPO özeti")
    result.vertical("Sürüm ve kayıt sayıları", _hpo_source(_args(values)).summary(), "hpo_ozet")
    return result


def _hpo_pack(values, folder):
    args = _hpo_args(values)
    path = folder / "hpo_gruplar.crn"
    report = _hpo_source(args).pack(cli._groups(_lines(values["groups"]), "TERİM"), path,
                                    source=cli._gencode(args), key=values.get("key") or "group",
                                    overlap=values.get("overlap") or "exclude", **cli._hpo_filters(args))
    result = Result("HPO gen grupları")
    _pack_result(result, report, path)
    return result


# --- ClinVar ---------------------------------------------------------------------------

def _clinvar_source(args):
    from crn.fetch import Clinvar
    source = Clinvar(release=args.release, assembly=args.assembly, sys_dir=args.sys_dir, verbose=False)
    if not source.is_ready():
        raise ValueError("ClinVar verisi bu derleme için hazır değil; Veri deposu sayfasından hazırlayın")
    return source


def _clinvar_variants(values, folder):
    args = _clinvar_args(values)
    rows = _clinvar_source(args).variants(_words(values.get("genes")) or None, limit=values.get("limit"),
                                          **cli._clinvar_filters(args))
    result = Result("ClinVar varyantları")
    result.table("Varyantlar", rows, "clinvar_varyantlar")
    return result


def _clinvar_genes(values, folder):
    args = _clinvar_args(values)
    result = Result("ClinVar: gen başına varyant sayıları")
    result.table("Genler", _clinvar_source(args).genes(**cli._clinvar_filters(args)), "clinvar_genler")
    return result


def _clinvar_symbols(values, folder):
    args = _clinvar_args(values)
    result = Result("ClinVar: gen sembolleri")
    result.lines("Semboller", _clinvar_source(args).symbols(**cli._clinvar_filters(args)), "clinvar_semboller")
    return result


def _clinvar_conditions(values, folder):
    args = _clinvar_args(values)
    filters = cli._clinvar_filters(args)
    genes = _words(values.get("gene"))
    if genes:
        filters["gene"] = genes
    rows = _clinvar_source(args).conditions(values.get("name"), informative=not values.get("all"),
                                            limit=values.get("limit"), **filters)
    result = Result("ClinVar: hastalıklar")
    result.table("Hastalıklar", rows, "clinvar_hastaliklar")
    return result


def _clinvar_summary(values, folder):
    result = Result("ClinVar özeti")
    result.vertical("Sürüm, derleme ve kayıt sayıları", _clinvar_source(_clinvar_args(values)).summary(),
                    "clinvar_ozet")
    return result


def _clinvar_pack(values, folder):
    args = _clinvar_args(values)
    path = folder / "clinvar_gruplar.crn"
    report = _clinvar_source(args).pack(cli._groups(_lines(values["groups"]), "KOŞUL"), path,
                                        source=cli._gencode(args), key=values.get("key") or "group",
                                        overlap=values.get("overlap") or "exclude",
                                        **cli._clinvar_filters(args))
    result = Result("ClinVar gen grupları")
    _pack_result(result, report, path)
    return result


# --- HGNC ------------------------------------------------------------------------------

def _hgnc_source():
    from crn.fetch import Hgnc
    source = Hgnc(verbose=False)
    if not source.is_ready():
        raise ValueError("HGNC verisi hazır değil; Veri deposu sayfasından hazırlayın")
    return source


def _hgnc_fields(values) -> Optional[List[str]]:
    return _list_or_none(values.get("fields"))


def _hgnc_columns(values, folder):
    result = Result("HGNC sütunları")
    result.lines("Sütunlar", _hgnc_source().columns, "hgnc_sutunlar")
    return result


def _hgnc_symbols(values, folder):
    result = Result("HGNC sembolleri")
    result.lines("Semboller", _hgnc_source().symbols(**cli._hgnc_filters(_lines(values.get("filters")))),
                 "hgnc_semboller")
    return result


def _hgnc_query(values, folder):
    result = Result("HGNC sorgusu")
    result.table("Genler", _hgnc_source().query(_hgnc_fields(values), **cli._hgnc_filters(_lines(values.get("filters")))),
                 "hgnc_sorgu")
    return result


def _hgnc_orthologs(values, folder):
    result = Result("HCOP ortologları")
    result.table("Ortologlar", _hgnc_source().orthologs(_hgnc_fields(values),
                                                        **cli._hgnc_filters(_lines(values.get("filters")))),
                 "hgnc_ortologlar")
    return result


# --- veri deposu -------------------------------------------------------------------------

def _update(values, folder):
    from crn.fetch import Clinvar, Hgnc, Hpo
    args = _args(values)
    target = values["target"]
    result = Result("Veri deposu güncelleme")
    if target == "ncbi":
        genes = _words(values.get("genes"))
        if not genes:
            raise ValueError("NCBI için en az bir gen gerekli")
        source = cli._ncbi(args)
        result.table("NCBI", [{"gen": g, "gene_id": source.update(g, force=values.get("force"))} for g in genes],
                     "ncbi_guncelleme")
    elif target == "gencode":
        release = cli._gencode(args, values.get("organism") or "human", values.get("release"),
                               prepare=True).update(force=values.get("force"))
        result.notes.append(f"GENCODE {release} hazır")
    elif target == "hpo":
        result.notes.append(f"HPO {Hpo(release=args.release, verbose=False).update(force=values.get('force'))} hazır")
    elif target == "clinvar":
        source = Clinvar(release=args.release, assembly=args.assembly, verbose=False)
        result.notes.append(f"ClinVar {source.update(force=values.get('force'))} ({args.assembly}) hazır")
    else:
        source = Hgnc(verbose=False)
        path = source.update(force=values.get("force"), species=_list_or_none(values.get("species")))
        result.notes.append(f"HGNC hazır: {Path(path).name} ({len(source.prepared_species())} ortolog türü)")
    return result


def status() -> List[Dict[str, str]]:
    """Yerel veri deposundaki kaynakların hazırlık durumu (ağ erişimi yapmaz)."""
    from crn.fetch import Clinvar, Gencode, Hgnc, Hpo
    rows = []

    def add(name: str, check: Callable[[], Any]) -> None:
        try:
            ready, detail = check()
        except Exception as error:  # durum sayfası hiçbir kaynak yüzünden çökmemeli
            ready, detail = False, str(error)
        rows.append({"kaynak": name, "hazır": ready, "ayrıntı": detail})

    def hpo():
        source = Hpo(verbose=False)
        return source.is_ready(), source.release or "kurulu sürüm yok"

    def hgnc():
        source = Hgnc(verbose=False)
        return source.is_ready(), f"{len(source.prepared_species())} ortolog türü" if source.is_ready() else ""

    def clinvar(assembly):
        def check():
            source = Clinvar(assembly=assembly, verbose=False)
            return source.is_ready(), source.release or "kurulu sürüm yok"
        return check

    def gencode(species):
        def check():
            source = Gencode(species=species, verbose=False)
            return source.is_ready(), getattr(source, "release", "") or ""
        return check

    add("GENCODE (insan)", gencode("human"))
    add("GENCODE (fare)", gencode("mouse"))
    add("HPO", hpo)
    add("HGNC / HCOP", hgnc)
    for assembly in clinvar_module.ASSEMBLIES:
        add(f"ClinVar ({assembly})", clinvar(assembly))
    trna = _trna_files()
    rows.append({"kaynak": "GtRNAdb (tAI)", "hazır": bool(trna), "ayrıntı": ", ".join(trna)})
    rows.append({"kaynak": "NCBI RefSeq", "hazır": True, "ayrıntı": "Gen başına istek anında indirilir"})
    return rows


# --- kayıt -------------------------------------------------------------------------------

_STRAND = Field("strand", "Girdinin zinciri", "select", "coding",
                [("coding", "Kodlayan (yalnızca T→U)"), ("template", "Kalıp (tümleyici RNA)")], width=6)

OPERATIONS: List[Operation] = [
    Operation("seq-info", "seq", "Dizi bilgisi", "Ad, tip, uzunluk ve GC yüzdesi.",
              _sequence_fields(), _seq_info),
    Operation("seq-revcomp", "seq", "Ters tümleyici", "DNA ya da RNA dizisinin karşı zinciri (5'→3').",
              _sequence_fields(), _seq_revcomp),
    Operation("seq-transcribe", "seq", "Transkripsiyon", "DNA'dan RNA.",
              _sequence_fields("dna") + [_STRAND], _seq_transcribe),
    Operation("seq-reverse-transcribe", "seq", "Ters transkripsiyon", "RNA'dan tümleyici cDNA.",
              _sequence_fields("rna"), _seq_reverse_transcribe),
    Operation("seq-translate", "seq", "Çeviri",
              "İlk nükleotitten itibaren çeviri; DNA kodlayan zincir sayılır.",
              _sequence_fields() + [GENETIC_CODE], _seq_translate),
    Operation("seq-orfs", "seq", "ORF taraması", "Altı okuma çerçevesinde açık okuma çerçeveleri.",
              _sequence_fields("dna") + [
                  GENETIC_CODE,
                  Field("min_length", "En küçük uzunluk (nt, stop dahil)", "int", width=6),
                  Field("alternative_starts", "Kodun tüm başlangıç kodonları", "check", width=6),
                  Field("with_sequences", "ORF dizilerini de göster", "check", True, width=6)], _seq_orfs),
    Operation("gene", "data", "Gen", "Genin DNA, transkript ve proteinleri; FASTA ve CRN çıktısı.",
              [Field("symbols", "Gen sembolleri", "text", required=True, placeholder="MEFV", group="Gen")]
              + _source_fields() + [
                  GENETIC_CODE,
                  Field("isoforms", "İzoformlara ayır", "check", width=6),
                  Field("fasta", "Gösterilecek diziler", "multi", [],
                        [("dna", "Genomik DNA"), ("rna", "Transkriptler"), ("cds", "CDS"), ("protein", "Proteinler")])],
              _gene),
    Operation("get", "data", "Kayıt indirme", "Erişim numarasıyla tek tek DNA, RNA ya da protein kaydı.",
              [Field("kind", "Kayıt türü", "select", "rna",
                     [("dna", "Genin genomik DNA'sı"), ("rna", "Transkript"), ("protein", "Protein")], width=4),
               Field("ids", "Kimlikler", "textarea", required=True, placeholder="NM_000243.3")]
              + _source_fields(), _get),
    Operation("region", "data", "Genomik bölge", "Kromozom ya da erişim numarası üzerinde bir aralık.",
              [Field("accession", "Kromozom / erişim", "text", required=True, placeholder="NC_000016.10", width=4),
               Field("start", "Başlangıç", "int", required=True, width=3),
               Field("end", "Bitiş", "int", required=True, width=3),
               Field("strand", "Zincir", "select", "+", pairs("+", "-"), width=2)]
              + _source_fields(), _region),
    Operation("taxonomy", "data", "Taksonomi", "Organizma adından NCBI Taxonomy ID'sine ya da tersine.",
              [Field("queries", "Adlar ya da taxid'ler", "textarea", required=True,
                     placeholder="Gallus gallus\nchicken\n9606", help="Satır başına bir sorgu"),
               Field("limit", "Ad başına en çok kayıt", "int", 10, width=4)], _taxonomy),

    Operation("cub-table", "cub", "Ölçüm tablosu",
              "Gen başına GC, ENC, SCUO, CDC, RCBS; referanslarla Fop, CAI, CBI, RCDI, CPB ve tAI.",
              _gene_fields() + _source_fields() + [
                  GENETIC_CODE,
                  Field("kingdom", "tAI kuralı", "select", "eukaryote",
                        [("eukaryote", "Ökaryot"), ("prokaryote", "Prokaryot")], width=6),
                  Field("correlations", "Korelasyon ısı haritası çiz (3+ gen)", "check", width=6)]
              + _reference_fields(), _cub_table, slow=True),
    Operation("cub-codons", "cub", "Kodon tablosu", "Kodon sayıları, binde kullanım ve RSCU.",
              _gene_fields() + _source_fields() + [
                  GENETIC_CODE,
                  Field("gene", "Yalnızca bu izoform", "text", width=6, placeholder="MEFV_NM_000243.3",
                        help="Boş: tüm genler birlikte"),
                  Field("plot", "RSCU grafiği çiz", "check", True, width=6)], _cub_codons),
    Operation("cub-plot", "cub", "Grafikler", "ENC, nötrallik, PR2, RSCU, CAI, COA ve korelasyon grafikleri.",
              [Field("kinds", "Grafik türleri", "multi", ["enc", "neutrality", "pr2", "rscu"], PLOT_KINDS,
                     group="Grafikler"),
               Field("labels", "Gen adlarını yaz", "check", width=6, group="Grafikler"),
               Field("gene", "RSCU grafiğinde izoform", "text", width=6, group="Grafikler",
                     help="Boş: tüm genler birlikte")]
              + _gene_fields() + _source_fields() + [GENETIC_CODE] + _reference_fields(), _cub_plot, slow=True),
    Operation("dco", "cub", "Diferansiyel kodon kullanımı",
              "İki gen grubunun kodon düzeyinde Fisher ve gen düzeyinde permütasyon testiyle karşılaştırılması.",
              _gene_fields("group_a", "A grubu genleri", "A grubu")
              + _gene_fields("group_b", "B grubu genleri", "B grubu") + [
                  Field("pack_file", "ya da iki grubu içeren paket (.crn)", "file", accept=".crn",
                        group="Gruplar", help="HPO / ClinVar gen grupları sayfasının çıktısı; adlar grup adıdır"),
                  Field("name_a", "A grubunun adı", "text", width=4, group="Gruplar"),
                  Field("name_b", "B grubunun adı", "text", width=4, group="Gruplar"),
                  Field("key", "Grup anahtarı (paket)", "text", "group", width=4, group="Gruplar"),
                  Field("report", "Rapor", "select", "robust", DCO_REPORTS, width=6, group="Test"),
                  Field("level", "Düzey", "select", "family",
                        [("family", "Aile (sinonim tercih)"), ("subfamily", "Alt aile"), ("global", "Global")],
                        width=6, group="Test"),
                  Field("fdr", "q eşiği", "float", 0.05, width=3, group="Test"),
                  Field("min_log2_or", "En küçük |log2 OR|", "float", 0.0, width=3, group="Test"),
                  Field("permutations", "Permütasyon sayısı", "int", 5000, width=3, group="Test",
                        help="En az test sayısı / q (aile düzeyinde 1180)"),
                  Field("seed", "Tohum", "int", 0, width=3, group="Test"),
                  Field("volcano", "Yanardağ grafiği çiz", "check", True, group="Test")]
              + _source_fields() + [GENETIC_CODE], _dco, slow=True),

    Operation("hpo-search", "hpo", "Terim arama", "HPO terimlerinde ad ve eş anlamlı arama.",
              [Field("text", "Metin", "text", required=True, placeholder="seizure", width=6),
               Field("limit", "En çok kayıt", "int", width=3),
               Field("release", "HPO sürümü", "text", width=3)], _hpo_search),
    Operation("hpo-genes", "hpo", "Terime bağlı genler", "Terim(ler) ve alt terimlerine bağlı genler.",
              [Field("terms", "Terimler", "textarea", required=True, placeholder="Seizure\nHP:0001251",
                     help="Satır başına bir terim adı ya da kimliği", group="Terimler")]
              + _hpo_filter_fields(), _hpo_genes),
    Operation("hpo-symbols", "hpo", "Gen sembolleri", "Terime bağlı genlerin sembol listesi.",
              [Field("terms", "Terimler", "textarea", required=True, placeholder="Ataxia", group="Terimler")]
              + _hpo_filter_fields(), _hpo_symbols),
    Operation("hpo-phenotypes", "hpo", "Genin fenotipleri", "Bir gene bağlı HPO terimleri.",
              [Field("gene", "Gen", "text", required=True, placeholder="MEFV", group="Gen")]
              + _hpo_filter_fields(), _hpo_phenotypes),
    Operation("hpo-diseases", "hpo", "Hastalık arama", "HPO hastalık notlarında arama.",
              [Field("name", "Hastalık adı", "text", required=True, placeholder="Familial Mediterranean",
                     group="Hastalık")] + _hpo_filter_fields(), _hpo_diseases),
    Operation("hpo-summary", "hpo", "Özet", "Sürüm ve kayıt sayıları.",
              [Field("release", "HPO sürümü", "text", width=4)], _hpo_summary),
    Operation("hpo-pack", "hpo", "Gen grupları (CRN)",
              "Fenotip gruplarının GENCODE ana transkriptlerini tek CRN listesine yazar.",
              _pack_fields("nobet=Seizure\nataksi=Ataxia") + _hpo_filter_fields(), _hpo_pack, slow=True),

    Operation("clinvar-variants", "clinvar", "Varyantlar", "Süzgece uyan ClinVar varyantları.",
              [Field("genes", "Genler", "text", placeholder="MEFV", width=8, group="Sorgu"),
               Field("limit", "En çok kayıt", "int", 500, width=4, group="Sorgu")]
              + _clinvar_filter_fields(), _clinvar_variants),
    Operation("clinvar-genes", "clinvar", "Gen başına sayılar", "Süzgece uyan varyantların gen başına sayıları.",
              _clinvar_filter_fields(), _clinvar_genes),
    Operation("clinvar-symbols", "clinvar", "Gen sembolleri", "Süzgece uyan varyantların genleri.",
              _clinvar_filter_fields(), _clinvar_symbols),
    Operation("clinvar-conditions", "clinvar", "Hastalık arama", "ClinVar koşullarında arama.",
              [Field("name", "Hastalık adı", "text", width=4, group="Sorgu"),
               Field("gene", "Yalnızca bu genler", "text", width=4, group="Sorgu"),
               Field("limit", "En çok kayıt", "int", width=2, group="Sorgu"),
               Field("all", "'not provided' gibi koşullar da", "check", width=2, group="Sorgu")]
              + _clinvar_filter_fields(), _clinvar_conditions),
    Operation("clinvar-summary", "clinvar", "Özet", "Sürüm, derleme ve kayıt sayıları.",
              [Field("release", "Arşiv ayı", "text", width=4),
               Field("assembly", "Derleme", "select", "GRCh38", pairs(*clinvar_module.ASSEMBLIES), width=4)],
              _clinvar_summary),
    Operation("clinvar-pack", "clinvar", "Gen grupları (CRN)",
              "Klinik koşul gruplarının GENCODE ana transkriptlerini tek CRN listesine yazar.",
              _pack_fields("fmf=OMIM:249100\nkistik=Cystic fibrosis") + _clinvar_filter_fields(),
              _clinvar_pack, slow=True),

    Operation("hgnc-columns", "hgnc", "Sütunlar", "HGNC gen tablosunun sütunları.", [], _hgnc_columns),
    Operation("hgnc-symbols", "hgnc", "Semboller", "Süzgece uyan onaylı gen sembolleri.",
              [Field("filters", "Süzgeçler (sütun=değer)", "textarea", placeholder="gene_group=Aquaporins",
                     help="Satır başına bir süzgeç; virgüllü değer öğelerden biriyle eşleşir")], _hgnc_symbols),
    Operation("hgnc-query", "hgnc", "Gen tablosu sorgusu", "Süzgece uyan satırlar ve seçilen sütunlar.",
              [Field("filters", "Süzgeçler (sütun=değer)", "textarea", placeholder="locus_group=protein-coding gene"),
               Field("fields", "Gösterilecek sütunlar", "text", placeholder="symbol,name,location")], _hgnc_query),
    Operation("hgnc-orthologs", "hgnc", "Ortologlar (HCOP)", "Tür ortologları.",
              [Field("filters", "Süzgeçler (sütun=değer)", "textarea", placeholder="human_symbol=MEFV"),
               Field("fields", "Gösterilecek sütunlar", "text")], _hgnc_orthologs),

    Operation("update", "system", "Veri deposunu hazırla",
              "Yerel kaynak verisini indirir. GENCODE 1,3 GB, ClinVar yaklaşık 450 MB indirir; sayfa iş bitene kadar bekler.",
              [Field("target", "Kaynak", "select", "hpo", pairs("ncbi", "gencode", "hpo", "hgnc", "clinvar"), width=4),
               Field("genes", "NCBI için genler", "text", width=8),
               Field("organism", "Organizma (ncbi, gencode)", "text", "human", width=4),
               Field("release", "Sürüm", "text", width=4),
               Field("assembly", "ClinVar derlemesi", "select", "GRCh38", pairs(*clinvar_module.ASSEMBLIES), width=4),
               Field("species", "HCOP türleri (hgnc)", "text", placeholder="chicken,7955", width=8),
               Field("force", "Yeniden indir", "check", width=4)], _update, slow=True),
]

BY_ID: Dict[str, Operation] = {op.id: op for op in OPERATIONS}
