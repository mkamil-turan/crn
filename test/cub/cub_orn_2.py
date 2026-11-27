"""Örnek 2: w, Fop, CAI ve CBI hesaplama (dört gruplu gen paneli).

Senaryo: Panel genlerinin kodon kullanımı, yüksek ifadeli bir referans gen setine
ne kadar benziyor?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır.
  2. Referans olarak GENCODE'dan ribozomal protein (RPL ve RPS) genleri alınır.
  3. Referansa göre w değerleri hesaplanır.
  4. Tüm genlerin Fop, CAI ve CBI değerleri tabloya yazılır; en küçük ve en büyük değerler,
     ortalama ± standart sapma ve grup ortalamaları özetlenir; CAI histogramı çizilir.

Çıktılar: test/cub/cikti/cub_orn_2/
Not: Referans, GENCODE'daki RPL ve RPS ailesi protein kodlayan genlerinin ana transkriptleridir
(82 gen) ve panelde bulunmaz; bu yüzden hiçbir genin değeri kendi dizisinden etkilenmez.
"""
import statistics
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, Adaptation, Synonymous
from crn.fetch import Gencode, Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_2"
CIKTI.mkdir(parents=True, exist_ok=True)

GRUPLAR = {
    "housekeeping": ["GAPDH", "ENO1", "ALDOA", "GPI", "HSP90AB1", "ACTB"],
    "kardiyomiyopati": ["MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "GC3 zengin": ["HBZ", "ACTA1", "HBA2", "APOA1"],
    "GC3 fakir": ["F9", "AFP", "ALB", "FGG"],
}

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

# 2. Referans: GENCODE'daki RPL ve RPS genlerinin ana transkriptleri.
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
syn = Synonymous(cub, reference=referans)
adp = Adaptation(cub, reference=referans)
print(cub, "| referans:", len(referans), "gen")

# 3. w: kodonun referanstaki sayısı / ailesindeki en büyük sayı. Lösin ailesi gösterilir.
w = adp.relative_adaptiveness()
sayim = referans.codon_counts()
print("w hesaplanan kodon sayısı:", len(w))
for kodon in cub.genetic_code.families["L"]:
    print(f"  {kodon}: sayı={sayim[kodon]:.0f}  w={w[kodon]:.3f}")

# 4. Tüm genler: tablo ve histogram.
print(f"\n{'Gen':<25}{'Fop':>7}{'CAI':>7}{'CBI':>8}")
degerler = {}
with open(CIKTI / "fop_cai_cbi.tsv", "w", encoding="utf-8") as dosya:
    dosya.write("gen\tfop\tcai\tcbi\n")
    for ad in cub.names:
        f, c, b = syn.fop(ad), adp.cai(ad), adp.cbi(ad)
        degerler[ad] = (f, c, b)
        print(f"{ad:<25}{f:>7.3f}{c:>7.3f}{b:>8.3f}")
        dosya.write(f"{ad}\t{f:.4f}\t{c:.4f}\t{b:.4f}\n")

# Özet: en küçük ve en büyük değer (gen), ortalama ± standart sapma (n - 1) ve grup ortalamaları.
grup_of = {gen.name: gen.features.first("grup") for gen in genler}
kisa = lambda ad: ad.split("_")[0]
print()
for i, olcut in enumerate(("Fop", "CAI", "CBI")):
    deger = {ad: v[i] for ad, v in degerler.items()}
    kucuk, buyuk = min(deger, key=deger.get), max(deger, key=deger.get)
    print(f"{olcut}: {deger[kucuk]:.3f} ({kisa(kucuk)}) – {deger[buyuk]:.3f} ({kisa(buyuk)}) | "
          f"ortalama {statistics.mean(deger.values()):.3f} ± {statistics.stdev(deger.values()):.3f}")
print(f"\n{'Grup ortalaması':<17}{'Fop':>7}{'CAI':>7}{'CBI':>8}")
for grup in GRUPLAR:
    satirlar = [v for ad, v in degerler.items() if grup_of[ad] == grup]
    print(f"{grup:<17}" + "".join(f"{statistics.mean(s[i] for s in satirlar):>{w}.3f}"
                                   for i, w in enumerate((7, 7, 8))))

# Optimal kodonlar: referansta RSCU > 1,6 olan eş anlamlı kodonlar (Fop ve CBI bunlara göre hesaplanır).
optimal = syn.optimal_codons()
print(f"\nOptimal kodon sayısı: {len(optimal)} / {len(w)} ({', '.join(sorted(optimal))})")
negatif = [kisa(ad) for ad, v in degerler.items() if v[2] < 0]
print("CBI'si negatif gen:", ", ".join(negatif) or "yok")

adp.plot_cai(bins=20, groups="grup", file_name=CIKTI / "cai_histogram.png")
print("\nÇıktılar:", CIKTI)
