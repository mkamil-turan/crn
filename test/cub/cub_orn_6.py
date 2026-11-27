"""Örnek 6: Nötrallik grafiği (plot_neutrality), dört gruplu gen paneli.

Senaryo: Kodon yanlılığını mutasyon baskısı mı (GC12 ~ GC3), seçilim mi
(GC12 sabit) belirliyor?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. neutrality() ile GC12 ~ GC3 doğrusunun eğimi, kesişimi ve R²'si alınır.
  3. GC12 ~ GC3 grafiği düz, gruplu ve gen adlı çizilir.

Çıktılar: test/cub/cikti/cub_orn_6/
Not: 20 gen küçük bir örneklemdir; sonuçlar yalnızca gösterim içindir.
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_6"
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

# 2. Nötrallik doğrusu.
veri = eff.neutrality()
print(f"GC12 = {veri['slope']:.4f} · GC3 + {veri['intercept']:.4f} | "
      f"R² = {veri['r2']:.4f} | n = {len(veri['points'])}")

# Özet: GC3 ve GC12 aralıkları (gen), köşegenin (y = x) üstünde kalan genler.
kisa = lambda ad: ad.split("_")[0]
for olcut, anahtar in (("GC3", "gc3"), ("GC12", "gc12")):
    deger = {p["gene"]: p[anahtar] for p in veri["points"]}
    kucuk, buyuk = min(deger, key=deger.get), max(deger, key=deger.get)
    print(f"{olcut}: {deger[kucuk]:.3f} ({kisa(kucuk)}) – {deger[buyuk]:.3f} ({kisa(buyuk)})")
ustte = [kisa(p["gene"]) for p in veri["points"] if p["gc12"] > p["gc3"]]
print(f"GC12 > GC3 olan gen: {len(ustte)} ({', '.join(ustte) or '-'})")

# 3. Grafikler.
eff.plot_neutrality(file_name=CIKTI / "notrallik.png")
eff.plot_neutrality(groups="grup", file_name=CIKTI / "notrallik_gruplu.png")
eff.plot_neutrality(groups="grup", labels=True, file_name=CIKTI / "notrallik_etiketli.png")

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
