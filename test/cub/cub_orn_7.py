"""Örnek 7: PR2 grafiği (plot_pr2), dört gruplu gen paneli.

Senaryo: 3. konumda A/U ve G/C dengesi bozulmuş mu (mutasyon ya da seçilim yanlılığı)?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Gen başına PR2 konumları (x = G3/(G3+C3), y = A3/(A3+U3)) alınır.
  3. Dört katlı dejenere kodonlar (varsayılan) ve tüm kodonlarla iki grafik çizilir.

Çıktılar: test/cub/cikti/cub_orn_7/
Not: Merkez (0,5; 0,5) A=U ve G=C dengesidir.
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, EffectiveCodons
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_7"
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

# 2. PR2 konumları (dört katlı kodonlar).
noktalar = eff.pr2_points()
print(f"\n{'gen':<25}{'x':>7}{'y':>7}")
for p in noktalar:
    print(f"{p['gene']:<25}{p['x']:>7.3f}{p['y']:>7.3f}")

# Özet: x ve y değerlerinin aralığı (gen), 0,5'in altında kalanlar ve dört bölgedeki gen sayıları.
kisa = lambda ad: ad.split("_")[0]
print()
for ad in ("x", "y"):
    deger = {p["gene"]: p[ad] for p in noktalar}
    kucuk, buyuk = min(deger, key=deger.get), max(deger, key=deger.get)
    print(f"{ad}: {deger[kucuk]:.3f} ({kisa(kucuk)}) – {deger[buyuk]:.3f} ({kisa(buyuk)}) | "
          f"0,5'in altında: {sum(v < 0.5 for v in deger.values())} / {len(deger)}")
bolgeler = {"x < 0,5 ve y < 0,5": [], "x < 0,5 ve y > 0,5": [], "x > 0,5 ve y > 0,5": [], "x > 0,5 ve y < 0,5": []}
for p in noktalar:
    anahtar = f"x {'<' if p['x'] < 0.5 else '>'} 0,5 ve y {'<' if p['y'] < 0.5 else '>'} 0,5"
    bolgeler[anahtar].append(kisa(p["gene"]))
for anahtar, adlar in bolgeler.items():
    print(f"{anahtar}: {len(adlar)} gen ({', '.join(adlar) or '-'})")

# 3. Grafikler.
eff.plot_pr2(groups="grup", labels=True, file_name=CIKTI / "pr2_dort_katli.png")
tum = sorted(cub.genetic_code.synonymous_codons)
eff.plot_pr2(codons=tum, groups="grup", file_name=CIKTI / "pr2_tum_kodonlar.png")

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
