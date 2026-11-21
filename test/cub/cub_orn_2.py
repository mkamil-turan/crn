"""Örnek 2: w, RSCU, CAI ve CBI hesaplama (kardiyomiyopati paneli).

Senaryo: Panel genlerinin kodon kullanımı, yüksek ifadeli kabul ettiğiniz bir
referans gen setine ne kadar benziyor?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır.
  2. Referans olarak sarkomer genleri seçilir.
  3. w hesaplanır ve elle kontrol edilir.
  4. Bir gen için RSCU, CAI ve CBI hesaplanır.
  5. Tüm genlerin CAI ve CBI değerleri tabloya yazılır, CAI histogramı çizilir.

Çıktılar: test/cub/cikti/cub_orn_2/
Not: Referans genler panelin içinde olduğu için kendi CAI'leri yüksek çıkar.
Gerçek çalışmada referans, panelden bağımsız yüksek ifadeli genlerden seçilir.
"""
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, Adaptation
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_2"
CIKTI.mkdir(parents=True, exist_ok=True)

PANEL = ["MYH7", "MYBPC3", "MYL2", "MYL3", "TNNT2", "TNNI3", "TPM1", "ACTC1", "LMNA", "PLN"]
REFERANS = ["MYH7", "MYL2", "MYL3", "ACTC1", "TPM1"]

# 1. Genleri al (her gen için ilk izoform) ve grup bilgisini yaz.
ncbi = Ncbi(verbose=False)
genler = {}
for sembol in PANEL:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gen = ncbi.gene(sembol).isoforms()[0]
    gen.features.set("grup", "referans" if sembol in REFERANS else "diger")
    genler[sembol] = gen

# 2. Panel ve referans.
cub = CUB(list(genler.values()))
referans = CUB([genler[s] for s in REFERANS])
adp = Adaptation(cub, reference=referans)
print(cub, "| referans:", len(referans), "gen")

# 3. w = kodonun referanstaki sayısı / ailesindeki en büyük sayı.
w = adp.relative_adaptiveness()
print("w hesaplanan kodon sayısı:", len(w))

# Elle kontrol: Lösin (6 kodon tek aile).
sayim = referans.codon_counts()
leu = cub.genetic_code.families["L"]
en_buyuk = max(sayim[c] for c in leu)
for c in leu:
    elle = sayim[c] / en_buyuk
    print(f"  {c}: sayı={sayim[c]:.0f}  w={w[c]:.3f}  elle={elle:.3f}")
    assert abs(w[c] - elle) < 1e-9

# 4. Bir gen için RSCU, CAI ve CBI.
ad = next(n for n in cub.names if n.startswith("MYBPC3"))
rscu = adp.synonymous.rscu(ad)
cai = adp.cai(ad)
cbi = adp.cbi(ad)
print(f"\n{ad}")
print(f"  RSCU (CUG): {rscu['CUG']:.2f}")
print(f"  CAI: {cai:.3f}")
print(f"  CBI: {cbi:.3f}")

# CAI'yi elle hesapla: w'lerin geometrik ortalaması.
n = cub.codon_counts(ad)
toplam = sum(n[c] for c in w)
elle_cai = math.exp(sum(n[c] * math.log(w[c]) for c in w if n[c]) / toplam)
print(f"  CAI (elle): {elle_cai:.3f}")
assert abs(cai - elle_cai) < 1e-9

# 5. Tüm genler: tablo ve histogram.
print(f"\n{'Gen':<22}{'CAI':>7}{'CBI':>8}")
with open(CIKTI / "cai_cbi.tsv", "w", encoding="utf-8") as dosya:
    dosya.write("gen\tcai\tcbi\n")
    for ad in cub.names:
        c, b = adp.cai(ad), adp.cbi(ad)
        print(f"{ad:<22}{c:>7.3f}{b:>8.3f}")
        dosya.write(f"{ad}\t{c:.4f}\t{b:.4f}\n")

adp.plot_cai(bins=10, groups="grup", file_name=CIKTI / "cai_histogram.png")
print("\nÇıktılar:", CIKTI)
