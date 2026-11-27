"""Örnek 5: ENC oranı dağılımı (plot_enc_ratio), dört gruplu gen paneli.

Senaryo: Genlerin gözlenen ENC'si GC3s'ten beklenenden ne kadar sapıyor?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. ENC oranlarının frekans dağılımı (histogram) düz ve gruplu çizilir;
     bin genişliği değiştirilir.

Çıktılar: test/cub/cikti/cub_orn_5/
Not: Oran = (ENC beklenen − ENC gözlenen) / ENC beklenen. ENC'si nan olan genler çizilmez.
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

# 2. Grafikler.
eff.plot_enc_ratio(file_name=CIKTI / "enc_orani.png")
eff.plot_enc_ratio(groups="grup", file_name=CIKTI / "enc_orani_gruplu.png")
eff.plot_enc_ratio(bin_width=0.1, groups="grup", file_name=CIKTI / "enc_orani_genis_bin.png")

cizilen = [p for p in eff.enc_points() if not math.isnan(p["enc"])]
print(f"Çizilen gen: {len(cizilen)} / {len(cub)}")

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
