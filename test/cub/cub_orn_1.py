"""Örnek 1: RSCU çubuk grafiği ve ısı haritası (kardiyomiyopati paneli).

Senaryo: Kardiyomiyopati genlerinin eş anlamlı kodon tercihini görmek
istiyorsunuz: tek bir gende hangi kodonlar tercih ediliyor, panelin genleri
birbirine benziyor mu?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır, her biri tek izoforma indirilir.
  2. Gen grubu (miyozin ilişkili, ince filament, diğer) features'a yazılır.
  3. RSCU, kodon sayımlarından elle yeniden hesaplanıp Synonymous.rscu ile karşılaştırılır
     ve her ailenin RSCU toplamının aile büyüklüğüne eşit olduğu denetlenir.
  4. Tek gen için çubuk grafik, tüm paneli birlikte (havuz) gösteren çubuk grafik ve
     gruplara göre ısı haritası çizilir.
  5. Çizilen RSCU'nun en yüksek/en düşük kodonları yazdırılır.

Çıktılar: test/cub/cikti/cub_orn_1/
Not: Genler sys/ içinde yoksa ilk çalıştırma internet ister (ncbi_orn_16 ile aynı
paneli indirir). Isı haritası satırları kümelemez; genler gruba göre dizilir.
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, Synonymous
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_1"
CIKTI.mkdir(parents=True, exist_ok=True)

GRUPLAR = {
    "miyozin": ["MYH7", "MYBPC3", "MYL2", "MYL3"],
    "ince_filament": ["TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "diger": ["LMNA", "PLN"],
}

# 1-2. Genler ve gruplar. Ncbi.gene sys/ncbi'daki kaydı kullanır.
ncbi = Ncbi(verbose=False)
genler = []
for grup, semboller in GRUPLAR.items():
    for sembol in semboller:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")            # aynı CDS'li izoformların çıkarıldığı uyarısı
            izoform = ncbi.gene(sembol).isoforms()[0]  # önce NM_ gelir
        izoform.features.set("grup", grup)
        genler.append(izoform)

cub = CUB(genler)
syn = Synonymous(cub)
print(cub, "|", len(cub), "gen")

# 3. Elle doğrulama: RSCU = N_kodon / (N_amino asit / aile büyüklüğü).
ad = next(n for n in cub.names if n.startswith("MYH7"))
kod = cub.genetic_code
sayim = cub.codon_counts(ad)
rscu = syn.rscu(ad)
en_buyuk = 0.0
for aa, aile in kod.families.items():
    if len(aile) < 2:
        continue
    n_aa = sum(sayim[c] for c in aile)
    if n_aa:
        for c in aile:
            elle = sayim[c] / (n_aa / len(aile))
            en_buyuk = max(en_buyuk, abs(elle - rscu[c]))
        assert abs(sum(rscu[c] for c in aile) - len(aile)) < 1e-9, f"{aa} ailesinin toplamı"
assert en_buyuk < 1e-9
print(f"{ad}: elle hesap ile rscu() en çok {en_buyuk:.1e} farklı; aile toplamları aile büyüklüğüne eşit")

# 4. Grafikler.
syn.plot_rscu(gene=ad, file_name=CIKTI / "rscu_tek_gen.png")
syn.plot_rscu(file_name=CIKTI / "rscu_panel_havuz.png")
syn.plot_rscu_heatmap(groups="grup", file_name=CIKTI / "rscu_isi_haritasi.png")

# 5. Grafikte görülecek uçlar.
sirali = sorted(((v, c) for c, v in rscu.items() if c in kod.synonymous_codons), reverse=True)
print("\nEn tercih edilen 3 kodon :", ", ".join(f"{c} {v:.2f} ({kod.table[c]})" for v, c in sirali[:3]))
print("En az kullanılan 3 kodon:", ", ".join(f"{c} {v:.2f} ({kod.table[c]})" for v, c in sirali[-3:]))
print("Tercih edilen (>1,6):", len(syn.preferred_codons(ad)), "| az kullanılan (<0,6):", len(syn.underused_codons(ad)))

for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
