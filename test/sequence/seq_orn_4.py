"""Örnek 4: Çok kayıtlı FASTA dosyasını yaz ve oku.

Senaryo: Birkaç contig'i tek bir FASTA dosyasında saklamak ve geri okumak
istiyorsunuz.

Bu örnekte:
  1. Farklı uzunlukta ve bir kısmı belirsiz baz (N) içeren altı DNA kaydı üretilir.
  2. Kayıtlar write_fasta ile tek dosyaya yazılır.
  3. Dosya from_fasta_file ile okunur; kayıt sayısı, adlar, uzunluklar ve
     dizilerin yazılanlarla aynı olduğu gösterilir.
  4. Geçersiz karakter içeren bir FASTA dosyasının okunurken yakalandığı gösterilir.

Çıktılar: test/sequence/cikti/seq_orn_4/
"""
import random
from pathlib import Path

from crn import DNA, write_fasta

CIKTI = Path(__file__).parent / "cikti" / "seq_orn_4"
CIKTI.mkdir(parents=True, exist_ok=True)

# 1. Sentetik kayıtlar. Tohum sabit olduğu için her çalıştırmada aynı diziler oluşur.
rastgele = random.Random(7)
profil = [("contig_1", 2400, False), ("contig_2", 1800, True),
          ("contig_3", 320, False), ("contig_4", 1500, True),
          ("contig_5", 3100, False), ("contig_6", 950, False)]


def uret(uzunluk: int, belirsiz: bool) -> str:
    # N, IUPAC alfabesinde belirsiz bazı gösterir; DNA bunu kabul eder.
    agirlik = [24, 24, 24, 24, 4] if belirsiz else [1, 1, 1, 1, 0]
    return "".join(rastgele.choices("ACGTN", weights=agirlik, k=uzunluk))


yazilan = [DNA(uret(u, n), name=ad) for ad, u, n in profil]

# 2. Yazma: tek dosyada altı kayıt.
yol = CIKTI / "contigler.fasta"
write_fasta(yazilan, yol)

# 3. Okuma ve karşılaştırma.
okunan = DNA.from_fasta_file(yol)
print(f"Yazılan: {len(yazilan)} kayıt | okunan: {len(okunan)} kayıt\n")
print(f"{'Kayıt':<10}{'nt':>6}  N içeriyor  Yazılanla aynı")
for y, o in zip(yazilan, okunan):
    print(f"{o.name:<10}{len(o):>6}  {str('N' in o):<10}  {o == y}")
print("\nİlk kaydın başlığı:", okunan[0].features.first("fasta_header"))

# 4. Bozuk dosya: DNA olarak okunurken geçersiz karakter, dosya ve satır numarasıyla bildirilir.
bozuk = CIKTI / "bozuk.fasta"
bozuk.write_text(">iyi_kayit\nATGCATGC\n>kotu_kayit\nATGC!!GC\n", encoding="utf-8")
try:
    DNA.from_fasta_file(bozuk)
except ValueError as hata:
    print("\nBozuk dosya yakalandı:", hata)

print("\nÇıktılar:", CIKTI)
