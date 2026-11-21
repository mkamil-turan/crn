"""Örnek 6: Nötrallik grafiği (plot_neutrality), kardiyomiyopati paneli.

Senaryo: Kodon yanlılığını mutasyon baskısı mı (GC12 ~ GC3), seçilim mi
(GC12 sabit) belirliyor?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. neutrality() eğimi, kesişimi ve R²'si saf Python ile elle yeniden hesaplanır.
  3. GC12 ~ GC3 grafiği düz, gruplu ve gen adlı çizilir.
  4. Eğime göre yorum yazdırılır.

Çıktılar: test/cub/cikti/cub_orn_6/
Not: Eğim 1'e yakınsa mutasyon baskısı, 0'a yakınsa seçilim baskın kabul edilir.
10 gen küçük bir örneklemdir; yorum yalnızca gösterim içindir.
"""
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_6"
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

# 2. Elle regresyon.
veri = eff.neutrality()
xy = [(p["gc3"], p["gc12"]) for p in veri["points"]]
n = len(xy)
mx, my = sum(x for x, _ in xy) / n, sum(y for _, y in xy) / n
sxx = sum((x - mx) ** 2 for x, _ in xy)
syy = sum((y - my) ** 2 for _, y in xy)
sxy = sum((x - mx) * (y - my) for x, y in xy)
egim = sxy / sxx
kesisim = my - egim * mx
r2 = sxy ** 2 / (sxx * syy)
assert abs(egim - veri["slope"]) < 1e-9
assert abs(kesisim - veri["intercept"]) < 1e-9
assert abs(r2 - veri["r2"]) < 1e-9
print(f"GC12 = {egim:.4f} · GC3 + {kesisim:.4f} | R² = {r2:.4f} | n = {n}")

# 3. Grafikler.
eff.plot_neutrality(file_name=CIKTI / "notrallik.png")
eff.plot_neutrality(groups="grup", file_name=CIKTI / "notrallik_gruplu.png")
eff.plot_neutrality(groups="grup", labels=True, file_name=CIKTI / "notrallik_etiketli.png")

# 4. Yorum.
if egim > 0.5:
    print("Eğim 1'e yakın: mutasyon baskısı baskın görünüyor.")
elif egim < 0.2:
    print("Eğim 0'a yakın: seçilim baskın görünüyor.")
else:
    print("Eğim ara değerde: mutasyon baskısı ve seçilim birlikte etkili.")

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
