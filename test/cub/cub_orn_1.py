"""Örnek 1: RSCU çubuk grafiği ve ısı haritası (dört gruplu gen paneli).

Senaryo: Eş anlamlı kodon tercihini görmek istiyorsunuz: tek bir gende hangi
kodonlar tercih ediliyor, gen grupları birbirinden ayrılıyor mu?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır, her biri tek izoforma indirilir.
  2. Gen grubu (housekeeping, kardiyomiyopati, GC3 zengin, GC3 fakir) features'a yazılır.
  3. Tek gen için RSCU alınır; tercih edilen ve az kullanılan kodonlar sayılır.
  4. Panelin her geni için RSCU'su 1,6'dan büyük ve 0,6'dan küçük kodonlar sayılır; bunların
     G/C ve A/U ile bitenlerinin payı grup bazında özetlenir.
  5. Tek gen için çubuk grafik, tüm paneli birlikte (havuz) gösteren çubuk grafik ve
     gruplara göre ısı haritası çizilir.

Çıktılar: test/cub/cikti/cub_orn_1/
Not: Gruplar. housekeeping: Ma ve ark. (2014) listesinde tüm dokularda tutarlı ifade edilen
genlerden; kardiyomiyopati: sarkomer genleri; GC3 zengin / GC3 fakir: Sueoka (1988) tablosundaki
insan genlerinden üçüncü konumda G+C oranı en yüksek / en düşük dörder gen. Genler sys/ içinde
yoksa ilk çalıştırma internet ister. Isı haritası satırları kümelemez; genler gruba göre dizilir.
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
    "housekeeping": ["GAPDH", "ENO1", "ALDOA", "GPI", "HSP90AB1", "ACTB"],
    "kardiyomiyopati": ["MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "GC3 zengin": ["HBZ", "ACTA1", "HBA2", "APOA1"],
    "GC3 fakir": ["F9", "AFP", "ALB", "FGG"],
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

# 3. Tek gen: lösin ailesinin RSCU değerleri ve eşik sayıları (RSCU > 1,6 ve < 0,6).
ad = next(n for n in cub.names if n.startswith("MYH7"))
rscu = syn.rscu(ad)
print(f"\n{ad} lösin kodonları:")
for kodon in cub.genetic_code.families["L"]:
    print(f"  {kodon}: {rscu[kodon]:.2f}")
print("Tercih edilen:", len(syn.preferred_codons(ad)), "| az kullanılan:", len(syn.underused_codons(ad)))

# 4. Panelin her geni: RSCU > 1,6 ve < 0,6 kodon sayısı; bunlardan G/C ve A/U ile bitenlerin payı.
grup_of = {gen.name: gen.features.first("grup") for gen in genler}
ozet = {grup: [] for grup in GRUPLAR}
en_yuksek = (0.0, "", "")
print(f"\n{'gen':<25}{'grup':<17}{'>1,6':>6}{'G/C %':>7}{'<0,6':>6}{'A/U %':>7}")
for gen in cub.names:
    yuksek = syn.preferred_codons(gen)                 # RSCU > 1,6
    dusuk = syn.underused_codons(gen)                  # RSCU < 0,6
    gc_pay = 100 * sum(kodon[2] in "GC" for kodon in yuksek) / len(yuksek)
    au_pay = 100 * sum(kodon[2] in "AU" for kodon in dusuk) / len(dusuk)
    print(f"{gen:<25}{grup_of[gen]:<17}{len(yuksek):>6}{gc_pay:>7.0f}{len(dusuk):>6}{au_pay:>7.0f}")
    ozet[grup_of[gen]].append((len(yuksek), gc_pay, len(dusuk), au_pay))
    for kodon, deger in syn.rscu(gen).items():
        if kodon in cub.genetic_code.synonymous_codons and deger > en_yuksek[0]:
            en_yuksek = (deger, gen, kodon)

print(f"\n{'grup':<17}{'>1,6 sayı':>11}{'G/C %':>10}{'<0,6 sayı':>11}{'A/U %':>10}   (gen başına en az–en çok)")
for grup, satirlar in ozet.items():
    aralik = [f"{min(s[i] for s in satirlar):.0f}–{max(s[i] for s in satirlar):.0f}" for i in range(4)]
    print(f"{grup:<17}{aralik[0]:>11}{aralik[1]:>10}{aralik[2]:>11}{aralik[3]:>10}")
print(f"En yüksek RSCU: {en_yuksek[0]:.2f} ({en_yuksek[1]}, {en_yuksek[2]})")

# 5. Grafikler.
syn.plot_rscu(gene=ad, file_name=CIKTI / "rscu_tek_gen.png")
syn.plot_rscu(file_name=CIKTI / "rscu_panel_havuz.png")
syn.plot_rscu_heatmap(groups="grup", file_name=CIKTI / "rscu_isi_haritasi.png")

print()
for dosya in sorted(CIKTI.glob("*.png")):
    print(f"{dosya.name:<24}{dosya.stat().st_size / 1e3:>7.0f} KB")
print("Çıktılar:", CIKTI)
