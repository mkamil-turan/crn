"""Örnek 1: Spinoserebellar ataksi (SCA) genlerinin diferansiyel kodon kullanımı.

Senaryo: SCA genleri, eş anlamlı kodon seçiminde kontrol genlerinden ayrılıyor mu?

Bu örnekte:
  1. HPO'dan adında "spinocerebellar ataxia" geçen hastalıkların genleri alınır.
  2. Kontrol olarak HPO'da fenotip notu olan, ama sinir sistemi ve göz anormalliği
     terimleriyle ilişkili olmayan genler alınır; hastalık genleri kontrolden çıkarılır.
  3. İki grup tek CRN dosyasına yazılır (grup adı features'a girer).
  4. Kodonlar küresel, aile ve alt aile düzeyinde test edilir.
  5. Aile düzeyindeki bulgular gen etiketleri 5000 kez karıştırılarak sınanır; Fisher'a göre anlamlı kodonlar
     ve yönleri (OR > 1: SCA grubunda göreli daha sık) listelenir.
  6. Düzeyler karşılaştırılır; her kodonun farkı sinonim, bileşim, karma ya da wobble
     olarak okunur.
  7. Yanardağ grafiği çizilir.

Çıktılar: test/dco/cikti/dco_1/
Not: Kontrol grubu gen uzunluğuna ve GC içeriğine göre eşleştirilmemiştir; permütasyon bu
farkları gidermez. Dış veri (HPO, GENCODE) yalnızca ilk çalıştırmada indirilir.
"""
import re
import warnings
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn import write_crn_list
from crn.cub import DifferentialCodonUsage
from crn.fetch import Hpo

CIKTI = Path(__file__).parent / "cikti" / "dco_1"
CIKTI.mkdir(parents=True, exist_ok=True)

TOHUM = 2026
PERMUTASYON = 5000
ILISKI = ["MENDELIAN", "POLYGENIC"]
KONTROL_DISI = ["Abnormality of the nervous system", "Abnormality of the eye"]


def gen_adi(gen):
    return gen.features.first("gene_name") or gen.name


# 1-2. Hastalık ve kontrol genleri.
hpo = Hpo(verbose=False)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")                    # kodlamayan genler sessizce düşer
    hasta = hpo.to_genes(disease=re.compile("spinocerebellar ataxia", re.I), association=ILISKI)
    havuz = hpo.to_genes("Phenotypic abnormality", exclude=KONTROL_DISI)
hasta_adlari = {gen_adi(g) for g in hasta}
kontrol = [g for g in havuz if gen_adi(g) not in hasta_adlari]
print(f"SCA {len(hasta)} gen | kontrol {len(kontrol)} gen")

# 3. Tek CRN dosyası.
liste = []
for ad, genler in (("SCA", hasta), ("kontrol", kontrol)):
    for gen in genler:
        gen.features.set("group", ad)
        liste.append(gen)
paket = CIKTI / "sca_kontrol.crn"
write_crn_list(liste, paket)

# 4. Üç düzeyde kodon testi.
dcu = DifferentialCodonUsage.from_crn(paket, "SCA", "kontrol")
print(dcu)
print(f"\n{'Düzey':<12}{'Kodon':>7}{'Fisher q<0,05':>15}")
for duzey in ("global", "family", "subfamily"):
    tablo = dcu.table(duzey, file_name=CIKTI / f"{duzey}.tsv")
    print(f"{duzey:<12}{len(tablo):>7}{sum(s['significant'] for s in tablo):>15}")


# Grupların toplam kodon sayısı; aile düzeyinde Fisher'a göre anlamlı kodonlar ve yön.
print(f"\nSCA: {dcu.a.total_codons():,} kodon | kontrol: {dcu.b.total_codons():,} kodon")
anlamli = dcu.significant("family")
print(f"Fisher q < 0,05 aile kodonu: {len(anlamli)} | OR > 1 (SCA'da göreli daha sık): {sum(r['odds_ratio'] > 1 for r in anlamli)}")
for r in anlamli:
    print(f"  {r['codon']} ({r['amino_acid']}) OR {r['odds_ratio']:.2f}, Fisher q {r['q']:.1e}")

# 5. Aile düzeyinde permütasyon.
saglam = dcu.robust("family", n=PERMUTASYON, seed=TOHUM)
print(f"\nPermütasyondan sonra sağlam aile kodonu: {len(saglam)}")
for s in saglam:
    print(f"  {s['codon']} ({s['amino_acid']}) OR {s['odds_ratio']:.2f}, Fisher q {s['q']:.1e}, "
          f"permütasyon q {s['perm_q']:.3f}")

# 6. Düzeyler arası okuma: önce Fisher'a göre, sonra permütasyondan geçenlere göre.
print(f"\n{'Düzeyler arası okuma':<22}{'Fisher':>8}{'Permütasyon':>13}")
fisher_okuma = Counter(s["reading"] or "anlamlı değil" for s in dcu.compare_levels(q=0.05))
perm_okuma = Counter(s["reading"] or "anlamlı değil"
                     for s in dcu.compare_levels(q=0.05, permutations=PERMUTASYON, seed=TOHUM))
for ad in ("sinonim", "bilesim", "karma", "wobble", "anlamlı değil"):
    print(f"  {ad:<20}{fisher_okuma.get(ad, 0):>8}{perm_okuma.get(ad, 0):>13}")

# 7. Yanardağ grafiği.
dcu.plot_volcano("family", file_name=CIKTI / "yanardag_aile.png")
print("\nÇıktılar:", CIKTI)
