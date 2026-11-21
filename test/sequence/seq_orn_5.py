"""Örnek 5: Kayan pencereyle diziyi parçalara böl.

Senaryo: Uzun bir DNA dizisini sabit uzunlukta, üst üste binen parçalara bölüp
her parça üzerinde ayrı çalışmak istiyorsunuz.

Bu örnekte:
  1. Sentetik bir DNA dizisi üretilir.
  2. sliding ile 200 nt pencereler 10 nt adımla çıkarılır.
  3. Pencerelerin sayısı, sınıfı ve uzunluğu gösterilir.
  4. Pencerelerin dizinin dilimleriyle aynı olduğu doğrulanır.

Çıktı: yalnızca ekran.
Not: Yalnızca tam pencereler döner; sonda pencereden kısa kalan parça alınmaz.
"""
import random

from crn import DNA

PENCERE = 200
ADIM = 10
UZUNLUK = 4000

# 1. Sentetik dizi. Tohum sabit olduğu için her çalıştırmada aynı dizi oluşur.
rastgele = random.Random(11)
promotor = DNA("".join(rastgele.choices("ACGT", k=UZUNLUK)), name="promotor_bolgesi")

# 2. Pencereler. Her eleman yine DNA'dır; bu yüzden pencereler üzerinde aynı metotlar çalışır.
pencereler = promotor.sliding(PENCERE, step_size=ADIM)
print(f"{promotor.name}: {len(promotor)} nt -> {len(pencereler)} pencere "
      f"({type(pencereler[0]).__name__} sınıfından)")
print("Pencere uzunlukları:", sorted({len(p) for p in pencereler}))

# 3. Doğrulama: pencereler dizinin dilimleridir ve komşu pencereler ADIM kadar kayar.
print(f"İlk pencere dizinin ilk {PENCERE} nt'ı mı:", pencereler[0] == promotor[:PENCERE])
print(f"Son pencere dizinin son {PENCERE} nt'ı mı:", pencereler[-1] == promotor[-PENCERE:])
print(f"Komşu pencereler {ADIM} nt kaymış mı:",
      all(a[ADIM:] == b[:-ADIM] for a, b in zip(pencereler, pencereler[1:])))
