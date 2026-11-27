"""Örnek 11: Uyum çözümlemesi (CorrespondenceAnalysis), dört gruplu gen paneli.

Senaryo: Genlerin eş anlamlı kodon kullanımındaki başlıca değişim ekseni nedir ve
gen grupları bu eksenlerde ayrılıyor mu?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Genlerin RSCU tablosu üzerinde uyum çözümlemesi yapılır.
  3. Eksenlerin açıkladığı atalet oranları ve genlerin ilk iki eksendeki koordinatları alınır;
     koordinatların grup aralıkları özetlenir.
  4. Gen koordinatları gruba göre renklenmiş saçılım grafiğiyle çizilir.

Çıktılar: test/cub/cikti/cub_orn_11/
Not: Hiçbir gende kullanılmayan kodonlar çözümlemeden çıkarılır; eksen sayısı
min(gen sayısı - 1, kodon sayısı - 1) ile sınırlıdır.
"""
import statistics
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # pencere açmadan dosyaya çiz

from crn.cub import CUB, CorrespondenceAnalysis
from crn.fetch import Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_11"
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

# 2. Uyum çözümlemesi.
coa = CorrespondenceAnalysis(cub)
print(cub, "| gen:", len(coa.genes), "| kodon:", len(coa.codons), "| eksen:", len(coa.eigenvalues))

# 3. Atalet oranları ve koordinatlar.
atalet = coa.inertia()
print("Atalet oranları:", "  ".join(f"eksen {i + 1} = {a:.3f}" for i, a in enumerate(atalet[:3])))
grup_of = {gen.name: gen.features.first("grup") for gen in genler}
print(f"\n{'gen':<25}{'grup':<17}{'eksen 1':>9}{'eksen 2':>9}")
with open(CIKTI / "koordinatlar.tsv", "w", encoding="utf-8") as dosya:
    dosya.write("gen\tgrup\teksen1\teksen2\n")
    for k in coa.coordinates(n_axes=2):
        print(f"{k['gene']:<25}{grup_of[k['gene']]:<17}{k['axis1']:>9.3f}{k['axis2']:>9.3f}")
        dosya.write(f"{k['gene']}\t{grup_of[k['gene']]}\t{k['axis1']:.4f}\t{k['axis2']:.4f}\n")

# Özet: ilk iki eksenin toplam atalet oranı ve her eksende grup aralıkları (gen) ile ortalamalar.
kisa = lambda ad: ad.split("_")[0]
print(f"\nİlk iki eksenin toplam atalet oranı: {atalet[0] + atalet[1]:.4f} | eksen sayısı: {len(atalet)} | gen: {len(coa.genes)} | kodon: {len(coa.codons)}")
koord = coa.coordinates(n_axes=2)
for eksen in ("axis1", "axis2"):
    print(f"\n{eksen}, grup")
    for grup in GRUPLAR:
        g = {k["gene"]: k[eksen] for k in koord if grup_of[k["gene"]] == grup}
        kucuk, buyuk = min(g, key=g.get), max(g, key=g.get)
        print(f"  {grup:<17}{g[kucuk]:>8.4f} ({kisa(kucuk)})".ljust(38) + f"{g[buyuk]:>8.4f} ({kisa(buyuk)})".ljust(18)
              + f"ort. {statistics.mean(g.values()):.6f}")

# 4. Grafikler.
coa.plot_coa(groups="grup", labels=True, file_name=CIKTI / "coa_eksen_1_2.png")
coa.plot_coa(x_axis=1, y_axis=3, groups="grup", file_name=CIKTI / "coa_eksen_1_3.png")
print("\nÇıktılar:", CIKTI)
