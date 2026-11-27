"""Örnek 9: tRNA ve kodon bağlamı ölçütleri (CodonContext), dört gruplu gen paneli.

Senaryo: Panel genlerinin kodonları insan tRNA havuzuna ne kadar uygun? CpG dinükleotidi
beklenenden az mı geçiyor, komşu kodon çiftleri referansa göre tercih ediliyor mu?

Bu örnekte:
  1. Panel genleri yerel NCBI deposundan (sys/ncbi) alınır ve gruplanır.
  2. Referans olarak GENCODE'dan ribozomal protein (RPL ve RPS) genleri alınır.
  3. GtRNAdb dosyasından antikodon başına tRNA gen sayısı okunur.
  4. Her gen için tAI, CpG göreli bolluğu (ρ; tüm dizide ve kodon sınırını aşan 3-1 çiftinde)
     ve CPB hesaplanır; en küçük ve en büyük değerler, ortalama ± standart sapma ve grup aralıkları özetlenir.

Çıktılar: test/cub/cikti/cub_orn_9/
Not: hg38-tRNAs.fa dosyası sys/gtrnadb/ içinde olmalıdır; yoksa
https://gtrnadb.ucsc.edu/genomes/eukaryota/Hsapi38/hg38-tRNAs.fa adresinden indirilir.
ρ = 1 beklenen düzeydir. CPB, referansta geçmeyen kodon çiftlerini dışarıda bırakır.
"""
import statistics
import warnings
from pathlib import Path

from crn.cub import CUB, CodonContext, read_trna_counts
from crn.fetch import Gencode, Ncbi
from crn.fetch._store import DEFAULT_SYS_DIR

CIKTI = Path(__file__).parent / "cikti" / "cub_orn_9"
CIKTI.mkdir(parents=True, exist_ok=True)

GRUPLAR = {
    "housekeeping": ["GAPDH", "ENO1", "ALDOA", "GPI", "HSP90AB1", "ACTB"],
    "kardiyomiyopati": ["MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "ACTC1"],
    "GC3 zengin": ["HBZ", "ACTA1", "HBA2", "APOA1"],
    "GC3 fakir": ["F9", "AFP", "ALB", "FGG"],
}
TRNA_DOSYASI = DEFAULT_SYS_DIR / "gtrnadb" / "hg38-tRNAs.fa"
if not TRNA_DOSYASI.is_file():
    raise SystemExit(f"{TRNA_DOSYASI} yok; dosyayı docstring'deki adresten indirin.")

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

# 2. Referans: GENCODE'daki RPL ve RPS genlerinin ana transkriptleri.
gencode = Gencode(verbose=False)
ribozomal = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for satir in gencode.genes(gene_type="protein_coding", name=r"^RP[LS]\d+[AXYL]?\d*$"):
        izoformlar = gencode.canonical(satir["gene_id"]).isoforms()
        if izoformlar:
            ribozomal.append(izoformlar[0])

cub = CUB(genler)
referans = CUB(ribozomal)
ctx = CodonContext(cub, reference=referans)
print(ctx)

# 3. tRNA gen sayıları.
trna = read_trna_counts(TRNA_DOSYASI)
print("antikodon sayısı:", len(trna), "| tRNA geni:", sum(trna.values()))

# 4. Tüm genler: tAI, ρ(CG) ve CPB.
ham = {}                                           # yuvarlanmamış değerler (özet için)
print(f"\n{'gen':<25}{'grup':<17}{'tAI':>7}{'ρ(CG)':>8}{'ρ(CG,3-1)':>11}{'CPB':>9}")
with open(CIKTI / "baglam.tsv", "w", encoding="utf-8") as dosya:
    dosya.write("gen\tgrup\ttai\trho_cg\trho_cg_31\tcpb\n")
    for gen in genler:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")            # CPB: referansta geçmeyen çiftler çıkarılır
            tai = ctx.tai(gen.name, trna_counts=trna)
            rho = ctx.rho(gen.name)["CG"]
            rho31 = ctx.rho(gen.name, frame="31")["CG"]
            cpb = ctx.cpb(gen.name)
        grup = gen.features.first("grup")
        ham[gen.name] = (tai, rho, rho31, cpb)
        print(f"{gen.name:<25}{grup:<17}{tai:>7.3f}{rho:>8.3f}{rho31:>11.3f}{cpb:>9.4f}")
        dosya.write(f"{gen.name}\t{grup}\t{tai:.4f}\t{rho:.4f}\t{rho31:.4f}\t{cpb:.4f}\n")

# Özet: en küçük ve en büyük değer (gen), ortalama ± standart sapma (n - 1), grup aralıkları.
kisa = lambda ad: ad.split("_")[0]
grup_of = {gen.name: gen.features.first("grup") for gen in genler}
degerler = {ad: {gen: v[k] for gen, v in ham.items()} for k, ad in enumerate(("tAI", "ρ(CG)", "ρ(CG,3-1)", "CPB"))}
print()
for ad, v in degerler.items():
    kucuk, buyuk = min(v, key=v.get), max(v, key=v.get)
    print(f"{ad:<10}{v[kucuk]:.4f} ({kisa(kucuk)}) – {v[buyuk]:.4f} ({kisa(buyuk)}) | "
          f"ortalama {statistics.mean(v.values()):.4f} ± {statistics.stdev(v.values()):.4f}")
for ad, v in degerler.items():
    print(f"\n{ad}, grup")
    for grup in GRUPLAR:
        g = {k: x for k, x in v.items() if grup_of[k] == grup}
        kucuk, buyuk = min(g, key=g.get), max(g, key=g.get)
        print(f"  {grup:<17}{g[kucuk]:>8.4f} ({kisa(kucuk)})".ljust(38) + f"{g[buyuk]:>8.4f} ({kisa(buyuk)})".ljust(18)
              + f"ort. {statistics.mean(g.values()):.4f}")
print(f"\nρ(CG) < 1 olan gen: {sum(x < 1 for x in degerler['ρ(CG)'].values())} / {len(genler)}")
print(f"ρ(CG,3-1) > 1 olan gen: {sum(x > 1 for x in degerler['ρ(CG,3-1)'].values())} ({', '.join(kisa(k) for k, x in degerler['ρ(CG,3-1)'].items() if x > 1) or '-'})")
print(f"CPB > 0 olan gen: {sum(x > 0 for x in degerler['CPB'].values())} / {len(genler)}")

# CPB: referansta hiç geçmeyen kodon çiftleri hesaptan çıkarılır; gendeki tüm çiftler içindeki payları.
puanlar = ctx.codon_pair_scores()
paylar = {}
for gen in genler:
    ciftler = cub.codon_pair_counts(gen.name)
    toplam = sum(ciftler.values())
    disarida = sum(n for cift, n in ciftler.items() if cift not in puanlar)
    paylar[gen.name] = (toplam, disarida, 100 * disarida / toplam)
kucuk, buyuk = min(paylar, key=lambda k: paylar[k][2]), max(paylar, key=lambda k: paylar[k][2])
print(f"CPB'de dışarıda kalan çift payı: %{paylar[kucuk][2]:.1f} ({kisa(kucuk)}) – %{paylar[buyuk][2]:.1f} ({kisa(buyuk)}) | "
      f"ortalama %{statistics.mean(p[2] for p in paylar.values()):.1f} | referansta {len(puanlar)} farklı çift")
print(f"gen başına çift sayısı: {min(p[0] for p in paylar.values())} – {max(p[0] for p in paylar.values())}; "
      f"dışarıda kalan çift (tekrarlı): {min(p[1] for p in paylar.values())} – {max(p[1] for p in paylar.values())}")
print("\nÇıktılar:", CIKTI)
