"""Örnek 1: Hasta genlerinin HGNC kayıtları ve fare/zebra balığı ortologları.

Senaryo: Kardiyomiyopati panelindeki insan genlerinin onaylı sembollerini,
konumlarını ve gen ailelerini görmek, ardından fare ve zebra balığındaki
karşılıklarını bulmak istiyorsunuz (model organizma deneyi için).

Bu örnekte:
  1. HGNC tablosu ve HCOP ortologları hazırlanır (sys/hgnc, ilk seferde iner).
  2. Panel genlerinin HGNC kaydı sorgulanır; HGNC'de olmayan sembol raporlanır.
  3. Tablodaki değerler values ile incelenir.
  4. Fare ve zebra balığı ortologları HCOP'tan alınır (taxid ile).
  5. Ortologlar destek veren veri tabanı sayısına göre süzülüp tabloda gösterilir.
  6. Kayıtlar ve ortologlar TSV olarak kaydedilir.

Çıktılar: test/hgnc/cikti/hgnc_orn_1/
Not: HGNC yalnızca insan genlerini adlandırır; başka türle bağ HCOP ortologları
üzerinden kurulur. Ham liste tek kaynağın (çoğu kez OrthoMCL) önerdiği zayıf
eşleşmeleri de içerir; bu yüzden en az EN_AZ_DESTEK veri tabanının desteklediği
ortologlar tutulur. Zebra balığı varsayılan 10 türde olmadığı için ilk istekte
yalnızca o türün HCOP dosyası indirilir. Bir gende birden çok ortolog çıkabilir
(zebra balığında gen kopyaları), gen başına tek satır varsayılmamalıdır.
"""
from collections import defaultdict
from pathlib import Path

from crn.fetch import Hgnc

CIKTI = Path(__file__).parent / "cikti" / "hgnc_orn_1"
CIKTI.mkdir(parents=True, exist_ok=True)

PANEL = ["MYH7", "MYBPC3", "TNNT2", "TNNI3", "LMNA", "TPM1", "ACTC1", "PLN", "YOKGEN"]
TURLER = {"mouse": 10090, "zebrafish": 7955}
EN_AZ_DESTEK = 4  # ortologu destekleyen en az veri tabanı sayısı

# 1. Hazırlık: sys/hgnc hazırsa ağa çıkılmaz.
hgnc = Hgnc(verbose=False)
hgnc.update()
print(hgnc, "| hazır tür sayısı:", len(hgnc.prepared_species()))

# 2. Panelin HGNC kaydı. Sembol eşleşmesi büyük/küçük harf duyarsızdır.
kayitlar = hgnc.query(symbol=PANEL, status="Approved",
                      fields=["symbol", "name", "locus_type", "location", "entrez_id", "gene_group"])
bulunan = {k["symbol"] for k in kayitlar}
print(f"\n{len(kayitlar)}/{len(PANEL)} gen HGNC'de onaylı; bulunamayan: {sorted(set(PANEL) - bulunan)}\n")
for k in sorted(kayitlar, key=lambda k: PANEL.index(k["symbol"])):
    print(f"{k['symbol']:<8}{k['location']:<10}{k['entrez_id']:>7}  {k['gene_group'][:45]}")

# 3. Sorgularda hangi değerler kullanılabilir? (tüm tablo üzerinde)
print("\nlocus_type değerleri (ilk 3):", list(hgnc.values("locus_type").items())[:3])

# 4. Ortologlar: tür adı yerine taxid ile seçilir.
ortologlar = hgnc.orthologs(human_symbol=sorted(bulunan), taxid=list(TURLER.values()),
                            fields=["species", "human_symbol", "ortholog_symbol",
                                    "ortholog_entrez_gene", "support"])

# 5. support, ortologu destekleyen veri tabanlarının virgülle ayrılmış listesidir.
tablo = defaultdict(lambda: defaultdict(set))
for r in ortologlar:
    if len(r["support"].split(",")) >= EN_AZ_DESTEK:
        tablo[r["human_symbol"]][r["species"]].add(r["ortholog_symbol"])
print(f"\nHam satır: {len(ortologlar)}, en az {EN_AZ_DESTEK} destekli ortolog: "
      f"{sum(len(t) for g in tablo.values() for t in g.values())}")

print(f"\n{'İnsan':<9}{'Fare':<12}Zebra balığı")
for sembol in PANEL:
    if sembol in tablo:
        fare = ",".join(sorted(tablo[sembol]["mouse"])) or "-"
        zebra = ",".join(sorted(tablo[sembol]["zebrafish"])) or "-"
        print(f"{sembol:<9}{fare:<12}{zebra}")
kopyali = [s for s in PANEL if len(tablo[s]["zebrafish"]) > 1] if tablo else []
print("Zebra balığında birden çok ortologu olan genler:", kopyali)

# 6. Kaydet.
Hgnc.write_tsv(kayitlar, CIKTI / "hgnc_kayitlari.tsv")
Hgnc.write_tsv(ortologlar, CIKTI / "ortologlar.tsv")
print("\nÇıktılar:", CIKTI)
