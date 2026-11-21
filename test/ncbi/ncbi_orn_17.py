"""Örnek 17: NcbiSession ile hız sınırı ve oturumun yaşam döngüsü.

Senaryo: NCBI, saniyede 3 istekten fazlasını (API anahtarsız) geri çevirir.
Birkaç genin NCBI Gene kimliğini art arda sorgulayacaksınız ve sınırı aşmadan,
hata almadan çalışmasını istiyorsunuz.

Bu örnekte:
  1. Oturum with bloğuyla açılır; API anahtarı varsa ortam değişkeninden alınır.
  2. Oturum üzerinden art arda 6 sorgu gönderilir (gen sembolü -> Gene kimliği).
  3. Geçen süre ve saniyedeki istek sayısı ölçülür.
  4. with bloğu bitince oturumun kapandığı, kapalı oturumun istek reddettiği gösterilir.

Çıktı: yalnızca ekran.
Not: Hız sınırını oturum kendisi uygular, istekler arasına bekleme koyar. API anahtarı
NCBI_API_KEY ortam değişkeninden okunur, koda yazılmaz; yoksa oturum anonim (3 istek/sn)
çalışır.
"""
import os
import time

from crn.fetch import NcbiSession

ADRES = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
GENLER = ["MEFV", "BRCA1", "TP53", "MYH7", "CFTR", "PAH"]

with NcbiSession(api_key=os.environ.get("NCBI_API_KEY")) as oturum:
    print(oturum)
    print("Oturum açık mı:", oturum.is_open())

    print(f"\n{'Gen':<8}Gene kimliği")
    baslangic = time.perf_counter()
    for gen in GENLER:
        yanit = oturum.get(ADRES, params={"db": "gene", "term": f"{gen}[sym] AND human[orgn]",
                                          "retmode": "json"})
        print(f"{gen:<8}{yanit.json()['esearchresult']['idlist'][0]}")
    sure = time.perf_counter() - baslangic
    print(f"\n{len(GENLER)} istek, {sure:.1f} sn, ortalama {len(GENLER) / sure:.1f} istek/sn")

print("\nwith bloğundan sonra oturum açık mı:", oturum.is_open())
try:
    oturum.get(ADRES)
except RuntimeError as hata:
    print("Kapalı oturumdan istek:", type(hata).__name__)
