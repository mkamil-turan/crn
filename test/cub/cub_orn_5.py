"""Örnek 5: ENC oranı dağılımı (plot_enc_ratio), kardiyomiyopati paneli.

Senaryo: Genlerin gözlenen ENC'si GC3s'ten beklenenden ne kadar sapıyor?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Oran = (ENC beklenen − ENC gözlenen) / ENC beklenen elle yeniden hesaplanıp
     enc_ratio ile karşılaştırılır.
  3. Oranların frekans dağılımı (histogram) düz ve gruplu çizilir; bin genişliği değiştirilir.
  4. Ortalama oran ve 0'dan en uzak gen yazdırılır.

Çıktılar: test/cub/cikti/cub_orn_5/
Not: Oran 0'dan büyükse gözlenen ENC beklenenden küçüktür (GC3s dışı yanlılık).
"""
import math
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_5"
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

# 2. Elle doğrulama.
noktalar = [p for p in eff.enc_points() if not math.isnan(p["enc"])]
for p in noktalar:
    elle = (p["expected_enc"] - p["enc"]) / p["expected_enc"]
    assert abs(elle - eff.enc_ratio(p["gene"])) < 1e-12

# 3. Grafikler.
eff.plot_enc_ratio(file_name=CIKTI / "enc_orani.png")
eff.plot_enc_ratio(groups="grup", file_name=CIKTI / "enc_orani_gruplu.png")
eff.plot_enc_ratio(bin_width=0.1, groups="grup", file_name=CIKTI / "enc_orani_genis_bin.png")

# 4. Özet.
oranlar = {p["gene"]: p["enc_ratio"] for p in noktalar}
ortalama = sum(oranlar.values()) / len(oranlar)
uzak = max(oranlar, key=lambda g: abs(oranlar[g]))
print(f"Gen sayısı: {len(oranlar)} | ortalama oran: {ortalama:+.3f}")
print(f"0'dan en uzak: {uzak} ({oranlar[uzak]:+.3f})")

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
