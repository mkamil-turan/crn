"""Örnek 4: ENC–GC3s grafiği (plot_enc), kardiyomiyopati paneli.

Senaryo: Kodon yanlılığı yalnızca 3. konum GC içeriğiyle (mutasyon baskısı)
açıklanabiliyor mu, yoksa seçilim gibi başka etkenler de var mı?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Gen başına (GC3s, ENC) noktaları ve Wright'ın beklenen eğrisi çizilir:
     düz, gruplu ve gen adlı üç grafik.
  3. Eğrinin altında / üstünde kalan genler sayılır.

Çıktılar: test/cub/cikti/cub_orn_4/
Not: Eğrinin altındaki genlerde yanlılık GC3s ile tek başına açıklanamaz.
ENC'si nan olan (çok kısa) genler çizilmez.
"""
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_4"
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

# 2. Grafikler.
eff.plot_enc(file_name=CIKTI / "enc_gc3s.png")
eff.plot_enc(groups="grup", file_name=CIKTI / "enc_gc3s_gruplu.png")
eff.plot_enc(groups="grup", labels=True, file_name=CIKTI / "enc_gc3s_etiketli.png")

# 3. Eğriye göre konum.
noktalar = [p for p in eff.enc_points() if not math.isnan(p["enc"])]
assert all(0 <= p["gc3s"] <= 1 and 20 <= p["enc"] <= 61 for p in noktalar)
alti = [p["gene"] for p in noktalar if p["enc"] < p["expected_enc"]]
ustu = [p["gene"] for p in noktalar if p["enc"] >= p["expected_enc"]]
print(f"Çizilen gen: {len(noktalar)} / {len(cub)}")
print(f"Eğrinin altında ({len(alti)}):", ", ".join(alti))
print(f"Eğrinin üstünde ({len(ustu)}):", ", ".join(ustu) or "-")

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
