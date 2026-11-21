"""Örnek 3: Etkin kodon sayısı (ENC) hesaplama (kardiyomiyopati paneli).

Senaryo: Panel genlerinde kodon kullanımı ne kadar yanlı? ENC 61 ise yanlılık
yok, 20 ise her amino asit için tek kodon kullanılıyor demektir.

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Bir gen için F (homozigotluk) değerleri alınır, Wright formülü
     Nc = 2 + 9/F2 + 1/F3 + 5/F4 + 3/F6 elle uygulanıp enc() ile karşılaştırılır.
  3. Beklenen ENC ve ENC oranı elle doğrulanır.
  4. Tüm genlerin ENC, GC3s, beklenen ENC ve oranı tabloya yazılır.

Çıktılar: test/cub/cikti/cub_orn_3/
Not: Elle hesap standart genetik kod içindir. Bir dejenerelik sınıfında F
bulunamazsa (çok kısa gen) ENC nan döner; tabloda nan görünür.
"""
import csv
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_3"
CIKTI.mkdir(parents=True, exist_ok=True)

GRUPLAR = {
    "miyozin": ["MYH7", "MYBPC3", "MYL2", "MYL3"],
    "ince_filament": ["TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "diger": ["LMNA", "PLN"],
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

# 2. Wright formülü elle (tek gen): sınıf başına F ortalaması.
ad = next(n for n in cub.names if n.startswith("MYH7"))
f = eff.homozygosity(ad)
siniflar = {}
for aa, aile in cub.codon_families().items():
    siniflar.setdefault(len(aile), []).append(aa)
ort = {}
for boy, aalar in siniflar.items():
    if boy == 1:
        continue
    degerler = [f[a] for a in aalar if f.get(a, 0) > 0]
    if degerler:
        ort[boy] = sum(degerler) / len(degerler)
ort.setdefault(3, (ort[2] + ort[4]) / 2)        # Ile: Wright'ın (F2 + F4) / 2 kuralı
elle = 2 + 9 / ort[2] + 1 / ort[3] + 5 / ort[4] + 3 / ort[6]
elle = min(elle, 61.0)                          # 61'i aşan değer 61'e indirilir
nc = eff.enc(ad)
assert abs(elle - nc) < 1e-9, (elle, nc)
assert 20 <= nc <= 61
print(f"{ad}: F2={ort[2]:.3f} F3={ort[3]:.3f} F4={ort[4]:.3f} F6={ort[6]:.3f}")
print(f"  elle Nc = {elle:.4f} | enc() = {nc:.4f}")

# 3. Beklenen ENC ve oran, elle.
assert abs(eff.expected_enc(0.5) - 60.5) < 1e-9      # 2 + 0,5 + 29 / (0,25 + 0,25)
gc3s = eff.composition.gc3s(ad)
beklenen = 2 + gc3s + 29 / (gc3s ** 2 + (1 - gc3s) ** 2)
assert abs(eff.expected_enc(gc3s) - beklenen) < 1e-12
assert abs(eff.enc_ratio(ad) - (beklenen - nc) / beklenen) < 1e-12
print(f"  GC3s = {gc3s:.3f} | beklenen ENC = {beklenen:.2f} | oran = {eff.enc_ratio(ad):+.3f}")

# 4. Tüm genler.
noktalar = eff.enc_points()
with open(CIKTI / "enc.tsv", "w", newline="") as dosya:
    yazici = csv.writer(dosya, delimiter="\t")
    yazici.writerow(["gen", "grup", "gc3s", "enc", "beklenen_enc", "enc_orani"])
    print(f"\n{'gen':<22}{'grup':<15}{'GC3s':>6}{'ENC':>7}{'beklenen':>10}{'oran':>8}")
    for p in noktalar:
        grup = next(g.features.first("grup") for g in genler if g.name == p["gene"])
        yazici.writerow([p["gene"], grup, f"{p['gc3s']:.4f}", f"{p['enc']:.2f}",
                         f"{p['expected_enc']:.2f}", f"{p['enc_ratio']:.4f}"])
        print(f"{p['gene']:<22}{grup:<15}{p['gc3s']:>6.3f}{p['enc']:>7.2f}"
              f"{p['expected_enc']:>10.2f}{p['enc_ratio']:>+8.3f}")
assert all(math.isnan(p["enc"]) or 20 <= p["enc"] <= 61 for p in noktalar)

for dosya in sorted(CIKTI.iterdir()):
    print(f"{dosya.name:<12}{dosya.stat().st_size / 1e3:>7.1f} KB")
print("Çıktılar:", CIKTI)
