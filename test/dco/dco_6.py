"""Örnek 6: Altı hastalık grubunun diferansiyel kodon kullanımı.

Senaryo: Hangi hastalık gen grupları, kontrol genlerinden aile düzeyinde kodon tercihi
bakımından ayrılıyor?

Bu örnekte:
  1. HPO'dan altı hastalık grubu alınır: spinoserebellar ataksi (SCA), Charcot-Marie-Tooth
     (CMT), retinitis pigmentosa (RP), yetişkin başlangıçlı nörodejenerasyon (ND), otizm
     ve şizofreni.
  2. Kontrol olarak HPO'da fenotip notu olan, ama sinir sistemi ve göz anormalliği
     terimleriyle ilişkili olmayan genler alınır; hastalık genleri kontrolden çıkarılır.
  3. Her grup kontrolle ayrı ayrı karşılaştırılır: aile düzeyinde Fisher testi ve gen
     etiketlerinin 5000 kez karıştırılmasıyla permütasyon.
  4. Sonuçlar tabloya yazılır; grup başına toplam kodon, Fisher'a göre anlamlı kodonların yönü ve sağlam
     kodonların OR değerleri ayrıca listelenir.

Çıktılar: test/dco/cikti/dco_6/
Not: Fisher sayıları yalnızca karşılaştırma içindir; bir kodon ancak hem Fisher'dan hem
permütasyondan geçerse sağlam sayılır. Kontrol grubu gen uzunluğuna ve GC içeriğine göre
eşleştirilmemiştir. Dış veri (HPO, GENCODE) yalnızca ilk çalıştırmada indirilir.
"""
import re
import warnings
from pathlib import Path

from crn import write_crn_list
from crn.cub import DifferentialCodonUsage
from crn.fetch import Hpo

CIKTI = Path(__file__).parent / "cikti" / "dco_6"
CIKTI.mkdir(parents=True, exist_ok=True)

TOHUM = 2026
PERMUTASYON = 5000
ILISKI = ["MENDELIAN", "POLYGENIC"]
KONTROL_DISI = ["Abnormality of the nervous system", "Abnormality of the eye"]

GRUPLAR = {
    "SCA": dict(disease=re.compile("spinocerebellar ataxia", re.I), association=ILISKI),
    "CMT": dict(disease=re.compile("charcot-marie-tooth", re.I), association=ILISKI),
    "RP": dict(disease=re.compile("retinitis pigmentosa", re.I), association=ILISKI),
    "ND": dict(disease=re.compile("alzheimer|parkinson|amyotrophic lateral|frontotemporal|huntington", re.I),
               association=ILISKI),
    "Otizm": dict(term="Autistic behavior", association=ILISKI, evidence=["PCS", "TAS"], min_frequency=0.3),
    "Sizofreni": dict(term="Schizophrenia"),
}


def gen_adi(gen):
    return gen.features.first("gene_name") or gen.name


hpo = Hpo(verbose=False)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")                    # kodlamayan genler sessizce düşer
    havuz = hpo.to_genes("Phenotypic abnormality", exclude=KONTROL_DISI)
print(f"Kontrol havuzu: {len(havuz)} gen\n")

sonuclar = []
ayrinti = []
print(f"{'Grup':<11}{'Gen':>5}{'Kontrol':>9}{'Fisher (aile)':>15}{'Sağlam':>8}  Sağlam kodonlar")
for ad, filtre in GRUPLAR.items():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        hasta = hpo.to_genes(**filtre)
    hasta_adlari = {gen_adi(g) for g in hasta}
    kontrol = [g for g in havuz if gen_adi(g) not in hasta_adlari]

    liste = []
    for grup, genler in ((ad, hasta), ("kontrol", kontrol)):
        for gen in genler:
            gen.features.set("group", grup)
            liste.append(gen)
    paket = CIKTI / f"{ad}_kontrol.crn"
    write_crn_list(liste, paket)

    dcu = DifferentialCodonUsage.from_crn(paket, ad, "kontrol")
    fisher = len(dcu.significant("family"))
    saglam = dcu.robust("family", n=PERMUTASYON, seed=TOHUM)
    kodonlar = ", ".join(s["codon"] for s in saglam)
    print(f"{ad:<11}{len(dcu.a):>5}{len(dcu.b):>9}{fisher:>15}{len(saglam):>8}  {kodonlar or '-'}")
    anlamli = dcu.significant("family")
    ayrinti.append((ad, dcu.a.total_codons(), dcu.b.total_codons(), len(anlamli), sum(r["odds_ratio"] > 1 for r in anlamli),
                    [(r["codon"], r["amino_acid"], r["odds_ratio"], r["perm_q"]) for r in saglam]))
    sonuclar.append({"grup": ad, "gen": len(dcu.a), "kontrol": len(dcu.b), "fisher_aile": fisher,
                     "saglam": len(saglam), "saglam_kodonlar": kodonlar})

print(f"\n{'Grup':<11}{'Grup kodon':>12}{'Kontrol kodon':>15}{'Fisher':>8}{'OR>1':>6}")
for ad, ka, kb, n, yon, sag in ayrinti:
    print(f"{ad:<11}{ka:>12,}{kb:>15,}{n:>8}{yon:>6}")
    for kod, aa, oran, perm_q in sag:
        print(f"    sağlam {kod} ({aa}) OR {oran:.2f}, permütasyon q {perm_q:.3f}")
Hpo.write_tsv(sonuclar, CIKTI / "ozet.tsv")
print("\nÇıktılar:", CIKTI)
