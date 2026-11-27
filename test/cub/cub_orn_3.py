"""Örnek 3: Etkin kodon sayısı (ENC) hesaplama (dört gruplu gen paneli).

Senaryo: Panel genlerinde kodon kullanımı ne kadar yanlı? ENC 61 ise yanlılık
yok, 20 ise her amino asit için tek kodon kullanılıyor demektir.

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Tüm genlerin GC3s, ENC, beklenen ENC ve ENC oranı alınır.
  3. Sonuçlar tabloya yazılır; en küçük ve en büyük değerler, ortalama ± standart sapma,
     beklenen ENC'nin altında kalan gen sayısı ve grup ortalamaları özetlenir.

Çıktılar: test/cub/cikti/cub_orn_3/
Not: Bir dejenerelik sınıfında F bulunamazsa (çok kısa gen) ENC nan döner;
tabloda nan görünür.
"""
import csv
import statistics
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_3"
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
eff = EffectiveCodons(cub)
print(cub, "|", len(cub), "gen")

# 2-3. Tüm genler.
noktalar = eff.enc_points()
with open(CIKTI / "enc.tsv", "w", newline="") as dosya:
    yazici = csv.writer(dosya, delimiter="\t")
    yazici.writerow(["gen", "grup", "gc3s", "enc", "beklenen_enc", "enc_orani"])
    print(f"\n{'gen':<25}{'grup':<17}{'GC3s':>6}{'ENC':>7}{'beklenen':>10}{'oran':>8}")
    for p in noktalar:
        grup = next(g.features.first("grup") for g in genler if g.name == p["gene"])
        yazici.writerow([p["gene"], grup, f"{p['gc3s']:.4f}", f"{p['enc']:.2f}",
                         f"{p['expected_enc']:.2f}", f"{p['enc_ratio']:.4f}"])
        print(f"{p['gene']:<25}{grup:<17}{p['gc3s']:>6.3f}{p['enc']:>7.2f}"
              f"{p['expected_enc']:>10.2f}{p['enc_ratio']:>+8.3f}")

# Özet: en küçük ve en büyük değer (gen), ortalama ± standart sapma (n - 1), eğrinin altında kalan gen sayısı.
grup_of = {gen.name: gen.features.first("grup") for gen in genler}
kisa = lambda ad: ad.split("_")[0]
print()
for ad, anahtar in (("ENC", "enc"), ("ENC oranı", "enc_ratio")):
    deger = {p["gene"]: p[anahtar] for p in noktalar}
    kucuk, buyuk = min(deger, key=deger.get), max(deger, key=deger.get)
    print(f"{ad}: {deger[kucuk]:.3f} ({kisa(kucuk)}) – {deger[buyuk]:.3f} ({kisa(buyuk)}) | "
          f"ortalama {statistics.mean(deger.values()):.3f} ± {statistics.stdev(deger.values()):.3f}")
altinda = sum(p["enc"] < p["expected_enc"] for p in noktalar)
print(f"Beklenen ENC'nin altında kalan gen: {altinda} / {len(noktalar)}")
print(f"\n{'Grup ortalaması':<17}{'ENC':>8}{'ENC oranı':>11}")
for grup in GRUPLAR:
    satirlar = [p for p in noktalar if grup_of[p["gene"]] == grup]
    print(f"{grup:<17}{statistics.mean(p['enc'] for p in satirlar):>8.2f}"
          f"{statistics.mean(p['enc_ratio'] for p in satirlar):>11.3f}")
print("\nÇıktılar:", CIKTI)
