"""Örnek 8: Nükleotit bileşimi (Composition), dört gruplu gen paneli.

Senaryo: Gen gruplarının baz bileşimi birbirinden ayrılıyor mu? Kodon kullanımı
ölçütlerini yorumlamadan önce bakılacak ilk veri, genlerin G+C içeriğidir.

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Her gen için GC%, GC1, GC2, GC12, GC3, GC3s ve AT3s hesaplanır.
  3. Bir gen için eş anlamlı kodonların 3. konumundaki baz oranları (A3s, U3s, G3s, C3s) alınır.
  4. Tablo TSV dosyasına yazılır; en küçük ve en büyük değerler, ortalama ± standart sapma, GC3s'in
     grup aralıkları ve panelin 3. konum baz oranları özetlenir.

Çıktılar: test/cub/cikti/cub_orn_8/
Not: GC% yüzdedir, ötekiler 0-1 arası orandır. GC3 bütün kodonların, GC3s yalnızca eş anlamlı
kodonların 3. konumuna bakar; AT3s, 1 - GC3s'tir.
"""
import statistics
import warnings
from pathlib import Path

from crn.cub import CUB, Composition
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_8"
CIKTI.mkdir(parents=True, exist_ok=True)

GRUPLAR = {
    "housekeeping": ["GAPDH", "ENO1", "ALDOA", "GPI", "HSP90AB1", "ACTB"],
    "kardiyomiyopati": ["MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "GC3 zengin": ["HBZ", "ACTA1", "HBA2", "APOA1"],
    "GC3 fakir": ["F9", "AFP", "ALB", "FGG"],
}

# 1. Genler: her sembol için ilk izoform; grup features'a yazılır.
ncbi = Ncbi(verbose=False)
genler = []
for grup, semboller in GRUPLAR.items():
    for sembol in semboller:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")            # aynı CDS'li izoformların çıkarıldığı uyarısı
            izoform = ncbi.gene(sembol).isoforms()[0]
        izoform.features.set("grup", grup)
        genler.append(izoform)

cub = CUB(genler)
comp = Composition(cub)
print(comp, "|", len(cub), "gen")

# 2. Tüm genler: bileşim ölçümleri.
OLCUMLER = ["gc_percent", "gc1", "gc2", "gc12", "gc3", "gc3s", "at3s"]
print(f"\n{'gen':<25}{'grup':<17}{'GC%':>7}{'GC1':>7}{'GC2':>7}{'GC12':>7}{'GC3':>7}{'GC3s':>7}{'AT3s':>7}")
with open(CIKTI / "bilesim.tsv", "w", encoding="utf-8") as dosya:
    dosya.write("gen\tgrup\tgc_yuzde\tgc1\tgc2\tgc12\tgc3\tgc3s\tat3s\n")
    for gen in genler:
        d = [getattr(comp, olcum)(gen.name) for olcum in OLCUMLER]
        grup = gen.features.first("grup")
        print(f"{gen.name:<25}{grup:<17}{d[0]:>7.2f}" + "".join(f"{x:>7.3f}" for x in d[1:]))
        dosya.write(f"{gen.name}\t{grup}\t{d[0]:.2f}\t" + "\t".join(f"{x:.4f}" for x in d[1:]) + "\n")

# Özet: en küçük ve en büyük değer (gen), ortalama ± standart sapma (n - 1), GC3s'in grup aralıkları.
kisa = lambda ad: ad.split("_")[0]
grup_of = {gen.name: gen.features.first("grup") for gen in genler}
deger = {olcum: {gen.name: getattr(comp, olcum)(gen.name) for gen in genler} for olcum in OLCUMLER}
print()
for olcum in OLCUMLER:
    v = deger[olcum]
    kucuk, buyuk = min(v, key=v.get), max(v, key=v.get)
    print(f"{olcum:<11}{v[kucuk]:.3f} ({kisa(kucuk)}) – {v[buyuk]:.3f} ({kisa(buyuk)}) | "
          f"ortalama {statistics.mean(v.values()):.3f} ± {statistics.stdev(v.values()):.3f}")
print(f"\n{'GC3s, grup':<17}{'en küçük':>16}{'en büyük':>16}{'ortalama':>10}")
for grup in GRUPLAR:
    v = {ad: x for ad, x in deger["gc3s"].items() if grup_of[ad] == grup}
    kucuk, buyuk = min(v, key=v.get), max(v, key=v.get)
    print(f"{grup:<17}{v[kucuk]:>8.3f} ({kisa(kucuk)})".ljust(41) + f"{v[buyuk]:>8.3f} ({kisa(buyuk)})".ljust(18)
          + f"{statistics.mean(v.values()):>7.3f}")
print(f"GC3s > 0,5 olan gen: {sum(x > 0.5 for x in deger['gc3s'].values())} / {len(genler)}")
print(f"GC3 > GC12 olan gen: {sum(deger['gc3'][ad] > deger['gc12'][ad] for ad in deger['gc3'])} / {len(genler)}")

# 3. Tek gen ve panel: eş anlamlı kodonların 3. konumundaki baz oranları.
ad = next(n for n in cub.names if n.startswith("MYH7"))
b = comp.base3s(ad)
print(f"\n{ad} 3. konum baz oranları (eş anlamlı kodonlar):")
print("  " + " | ".join(f"{baz}3s = {b[baz]:.3f}" for baz in "AUGC"))
p = comp.base3s()                                  # gene verilmezse panelin tüm genleri birlikte
print("Panel (tüm genler birlikte) 3. konum baz oranları (eş anlamlı kodonlar):")
print("  " + " | ".join(f"{baz}3s = {p[baz]:.3f}" for baz in "AUGC"))
print("\nÇıktılar:", CIKTI)
