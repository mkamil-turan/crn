"""Örnek 12: Özet tablo ve ölçütler arası korelasyon (summary_table), dört gruplu gen paneli.

Senaryo: Bütün ölçütleri her gen için tek tabloda toplamak ve ölçütlerin birbiriyle
ilişkisine bakmak istiyorsunuz.

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Referans, konak ve genom kümesi olarak GENCODE'dan ribozomal protein (RPL ve RPS) genleri
     alınır; tRNA gen sayıları GtRNAdb dosyasından okunur.
  3. summary_table her gen için tüm ölçütleri tek satırda verir ve TSV'ye yazar.
  4. Seçili ölçütlerin Pearson korelasyonu alınır, en güçlü çiftler ve GC3s satırı özetlenir, ısı haritası çizilir.

Çıktılar: test/cub/cikti/cub_orn_12/
Not: hg38-tRNAs.fa dosyası sys/gtrnadb/ içinde olmalıdır; yoksa
https://gtrnadb.ucsc.edu/genomes/eukaryota/Hsapi38/hg38-tRNAs.fa adresinden indirilir.
Korelasyon 20 gen üzerindendir; sonuçlar yalnızca gösterim içindir.
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, correlation_matrix, plot_correlations, read_trna_counts, summary_table
from crn.fetch import Gencode, Ncbi
from crn.fetch._store import DEFAULT_SYS_DIR

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_12"
CIKTI.mkdir(parents=True, exist_ok=True)

GRUPLAR = {
    "housekeeping": ["GAPDH", "ENO1", "ALDOA", "GPI", "HSP90AB1", "ACTB"],
    "kardiyomiyopati": ["MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "GC3 zengin": ["HBZ", "ACTA1", "HBA2", "APOA1"],
    "GC3 fakir": ["F9", "AFP", "ALB", "FGG"],
}
SUTUNLAR = ["GC3s", "ENC", "SCUO", "CDC", "RCBS", "Fop", "CAI", "CBI", "tAI"]
TRNA_DOSYASI = DEFAULT_SYS_DIR / "gtrnadb" / "hg38-tRNAs.fa"
if not TRNA_DOSYASI.is_file():
    raise SystemExit(f"{TRNA_DOSYASI} yok; dosyayı docstring'deki adresten indirin.")

# 1. Panel genleri: her sembol için ilk izoform; grup features'a yazılır.
ncbi = Ncbi(verbose=False)
genler = []
for grup, semboller in GRUPLAR.items():
    for sembol in semboller:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")            # aynı CDS'li izoformların çıkarıldığı uyarısı
            izoform = ncbi.gene(sembol).isoforms()[0]
        izoform.features.set("grup", grup)
        genler.append(izoform)

# 2. Referans, konak ve genom kümesi; tRNA gen sayıları.
gencode = Gencode(verbose=False)
ribozomal = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for satir in gencode.genes(gene_type="protein_coding", name=r"^RP[LS]\d+[AXYL]?\d*$"):
        izoformlar = gencode.canonical(satir["gene_id"]).isoforms()
        if izoformlar:
            ribozomal.append(izoformlar[0])

cub = CUB(genler)
referans = CUB(ribozomal)
trna = read_trna_counts(TRNA_DOSYASI)
print(cub, "| referans:", len(referans), "gen")

# 3. Özet tablo.
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    satirlar = summary_table(cub, reference=referans, host=referans, genome=referans,
                             trna_counts=trna, protein=False, file_name=CIKTI / "ozet.tsv")
print("Satır:", len(satirlar), "| sütun:", len(satirlar[0]))
print("Sütunlar:", ", ".join(c for c in satirlar[0] if c != "gene"))

# 4. Korelasyon matrisi ve ısı haritası.
sutunlar, matris = correlation_matrix(satirlar, columns=SUTUNLAR)
print(f"\n{'':<6}" + "".join(f"{s:>7}" for s in sutunlar))
for ad, satir in zip(sutunlar, matris):
    print(f"{ad:<6}" + "".join(f"{r:>7.2f}" for r in satir))


# Özet: GC3s ile öteki ölçütler arasındaki korelasyon, en güçlü pozitif ve negatif çift.
iGC = sutunlar.index("GC3s")
print("\nGC3s ile korelasyon: " + ", ".join(f"{ad} {matris[iGC][k]:.3f}" for k, ad in enumerate(sutunlar) if k != iGC))
ciftler = [(matris[i][j], sutunlar[i], sutunlar[j]) for i in range(len(sutunlar)) for j in range(i + 1, len(sutunlar))]
ciftler.sort()
print(f"Çift sayısı: {len(ciftler)} | en güçlü negatif: {ciftler[0][1]}–{ciftler[0][2]} {ciftler[0][0]:.3f} | en güçlü pozitif: {ciftler[-1][1]}–{ciftler[-1][2]} {ciftler[-1][0]:.3f}")
print("En küçük |r|: " + f"{min(ciftler, key=lambda c: abs(c[0]))[1]}–{min(ciftler, key=lambda c: abs(c[0]))[2]} {min(ciftler, key=lambda c: abs(c[0]))[0]:.3f}")
print("Özet tablo sütunları (gen hariç):", len([c for c in satirlar[0] if c != "gene"]))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    plot_correlations(cub, columns=SUTUNLAR, annotate=True, reference=referans,
                      trna_counts=trna, protein=False, file_name=CIKTI / "korelasyon.png")
print("\nÇıktılar:", CIKTI)
