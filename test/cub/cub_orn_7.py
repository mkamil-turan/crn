"""Örnek 7: PR2 grafiği (plot_pr2), kardiyomiyopati paneli.

Senaryo: 3. konumda A/U ve G/C dengesi bozulmuş mu (mutasyon ya da seçilim yanlılığı)?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. PR2 konumları (x = G3/(G3+C3), y = A3/(A3+U3)) elle sayımla doğrulanır.
  3. Dört katlı dejenere kodonlar (varsayılan) ve tüm kodonlarla iki grafik çizilir.
  4. Merkeze (0,5; 0,5) göre sapma yazdırılır.

Çıktılar: test/cub/cikti/cub_orn_7/
Not: Merkez A=U ve G=C dengesidir; x > 0,5 G'nin, y > 0,5 A'nın tercih edildiğini gösterir.
"""
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_7"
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

# 2. Elle doğrulama (tek gen, dört katlı kodonlar).
ad = cub.names[0]
sayim = cub.codon_counts(ad)
say = {b: sum(sayim.get(c, 0) for c in cub.fourfold_codons() if c[2] == b) for b in "ACGU"}
pr2 = eff.pr2(ad)
assert abs(pr2["x"] - say["G"] / (say["G"] + say["C"])) < 1e-12
assert abs(pr2["y"] - say["A"] / (say["A"] + say["U"])) < 1e-12
print(f"{ad}: x = {pr2['x']:.3f}, y = {pr2['y']:.3f}")

# 3. Grafikler.
eff.plot_pr2(groups="grup", labels=True, file_name=CIKTI / "pr2_dort_katli.png")
tum = sorted(cub.genetic_code.synonymous_codons)
eff.plot_pr2(codons=tum, groups="grup", file_name=CIKTI / "pr2_tum_kodonlar.png")

# 4. Merkezden sapma.
noktalar = eff.pr2_points()
assert all(0 <= p["x"] <= 1 and 0 <= p["y"] <= 1 for p in noktalar)
print(f"\n{'gen':<22}{'x':>7}{'y':>7}{'merkezden':>11}")
for p in noktalar:
    print(f"{p['gene']:<22}{p['x']:>7.3f}{p['y']:>7.3f}{math.hypot(p['x'] - .5, p['y'] - .5):>11.3f}")

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
