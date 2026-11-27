"""Örnek 10: Entropi ve sapma ölçütleri (Divergence), dört gruplu gen paneli.

Senaryo: Genlerin kodon kullanımı ne kadar düzensiz (SCUO), baz bileşiminden
beklenenden ne kadar sapıyor (CDC, RCBS) ve bir konak referansından ne kadar farklı (RCDI)?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Konak referansı olarak GENCODE'dan ribozomal protein (RPL ve RPS) genleri alınır.
  3. Her gen için SCUO, CDC, RCBS ve RCDI hesaplanır; en küçük ve en büyük değerler, ortalama ± standart
     sapma, grup aralıkları ve RCDI'da konak referansında geçmediği için çıkarılan kodon uyarıları özetlenir.

Çıktılar: test/cub/cikti/cub_orn_10/
Not: SCUO 0 yanlılık yok, 1 her amino asit için tek kodon demektir. CDC ve RCBS'de 0, kullanımın
yalnızca baz bileşiminden beklenenle aynı olduğunu gösterir. RCDI = 1 konakla aynı kullanımdır.
Referansta hiç geçmeyen kodonlar RCDI'dan çıkarılır.
"""
import statistics
import warnings
from pathlib import Path

from crn.cub import CUB, Divergence
from crn.fetch import Gencode, Ncbi

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_10"
CIKTI.mkdir(parents=True, exist_ok=True)

GRUPLAR = {
    "housekeeping": ["GAPDH", "ENO1", "ALDOA", "GPI", "HSP90AB1", "ACTB"],
    "kardiyomiyopati": ["MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "GC3 zengin": ["HBZ", "ACTA1", "HBA2", "APOA1"],
    "GC3 fakir": ["F9", "AFP", "ALB", "FGG"],
}

# 1. Panel genleri: her sembol için ilk izoform; grup features'a yazılır.
ncbi = Ncbi(verbose=False)
genler = []
for grup, semboller in GRUPLAR.items():
    for sembol in semboller:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")            # aynı CDS'li izoformların çıkarıldığı uyarısı
            izoform = ncbi.gene(sembol).isoforms()[0]
        izoform.features.set("grup", grup)
        genler.append(izoform)

# 2. Konak referansı: GENCODE'daki RPL ve RPS genlerinin ana transkriptleri.
gencode = Gencode(verbose=False)
ribozomal = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for satir in gencode.genes(gene_type="protein_coding", name=r"^RP[LS]\d+[AXYL]?\d*$"):
        izoformlar = gencode.canonical(satir["gene_id"]).isoforms()
        if izoformlar:
            ribozomal.append(izoformlar[0])

cub = CUB(genler)
konak = CUB(ribozomal)
div = Divergence(cub, reference=konak)
print(cub, "| konak referansı:", len(konak), "gen")

# 3. Tüm genler: SCUO, CDC, RCBS ve RCDI.
ham, uyari_say = {}, {}
print(f"\n{'gen':<25}{'grup':<17}{'SCUO':>7}{'CDC':>7}{'RCBS':>7}{'RCDI':>7}")
with open(CIKTI / "sapma.tsv", "w", encoding="utf-8") as dosya:
    dosya.write("gen\tgrup\tscuo\tcdc\trcbs\trcdi\n")
    for gen in genler:
        with warnings.catch_warnings(record=True) as uyarilar:
            warnings.simplefilter("always")            # RCDI: referansta geçmeyen kodonlar çıkarılır
            d = [div.scuo(gen.name), div.cdc(gen.name), div.rcbs(gen.name), div.rcdi(gen.name)]
        ham[gen.name] = d
        uyari_say[gen.name] = [str(u.message) for u in uyarilar]
        grup = gen.features.first("grup")
        print(f"{gen.name:<25}{grup:<17}" + "".join(f"{x:>7.3f}" for x in d))
        dosya.write(f"{gen.name}\t{grup}\t" + "\t".join(f"{x:.4f}" for x in d) + "\n")
# Özet: en küçük ve en büyük değer (gen), ortalama ± standart sapma (n - 1), grup aralıkları.
kisa = lambda ad: ad.split("_")[0]
grup_of = {gen.name: gen.features.first("grup") for gen in genler}
degerler = {ad: {g: v[k] for g, v in ham.items()} for k, ad in enumerate(("SCUO", "CDC", "RCBS", "RCDI"))}
print()
for ad, v in degerler.items():
    kucuk, buyuk = min(v, key=v.get), max(v, key=v.get)
    print(f"{ad:<6}{v[kucuk]:.4f} ({kisa(kucuk)}) – {v[buyuk]:.4f} ({kisa(buyuk)}) | "
          f"ortalama {statistics.mean(v.values()):.6f} ± {statistics.stdev(v.values()):.6f}")
for ad, v in degerler.items():
    print(f"\n{ad}, grup")
    for grup in GRUPLAR:
        g = {k: x for k, x in v.items() if grup_of[k] == grup}
        kucuk, buyuk = min(g, key=g.get), max(g, key=g.get)
        print(f"  {grup:<17}{g[kucuk]:>8.4f} ({kisa(kucuk)})".ljust(38) + f"{g[buyuk]:>8.4f} ({kisa(buyuk)})".ljust(18)
              + f"ort. {statistics.mean(g.values()):.6f}")
print(f"\nRCDI > 1 olan gen: {sum(x > 1 for x in degerler['RCDI'].values())} / {len(genler)}")
uyarili = {kisa(g): u for g, u in uyari_say.items() if u}
print(f"Uyarı veren gen sayısı: {len(uyarili)} / {len(genler)}")
for g, u in list(uyarili.items())[:3]: print("  ", g, u[:2])

print("\nÇıktılar:", CIKTI)
