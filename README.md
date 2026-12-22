# N–M Etkileşim Diyagramı (v2.1.1)

**Geliştiren: Tolga Yılmaz**

Dikdörtgen betonarme kolon için N–M etkileşim diyagramı (TS500 / TBDY 2018).

## Çalıştır

**https://drtolgayilmaz.github.io/column-interaction/**

Kurulum gerekmez, tarayıcıda çalışır.

- **Web sürümü:** [`docs/index.html`](docs/index.html). GitHub Pages ile yayınlanır, tüm hesap tarayıcıda yapılır.
- **Masaüstü sürümü:** [`colintv5demo.py`](colintv5demo.py). Tkinter ile yazılmıştır; numpy, pandas ve matplotlib gerekir.

İki sürüm aynı hesap modelini kullanır ve aynı sonucu verir.

## Hesap modeli

- Eşdeğer dikdörtgen beton gerilme bloğu kullanılır: derinliği k₁·c, gerilmesi k₃·f_cd. k₁ TS500'e göre hesaplanır.
- c ≤ h iken basınç yüzünde ε_cu = 0,003 alınır.
- c > h iken birim deformasyon doğrusu, basınç yüzünden h/3 derinlikteki noktada ε = 0,002 sabit kalacak şekilde döner (pivot). Saf eksenel basınçta her noktada 0,002 olur.
- Çelik elasto-plastik kabul edilir (E_s, f_yd).
- Basınç bloğu içindeki donatının yer değiştirdiği beton düşülür. Her katman, t = A_s/b kalınlığında bir şerit olarak modellenir; aynı konumdaki satırlar tek şerit sayılır.
- Diyagram kapalıdır. M⁺ tarafında +h/2 (üst) yüzü, M⁻ tarafında −h/2 (alt) yüzü basınçtadır.
- Çizilen sınırlar:
  - TS500: N = 0,9·f_cd·A_c
  - TBDY: N = 0,40·f_ck·A_c
  - e_min = 15 + 0,03·h (mm)
- `x` değeri kesit merkezinden ölçülür.

## Kullanım (web)

- Donatı her sıra için **adet, çap φ (mm) ve konum x (mm)** olarak girilir. Alan kendiliğinden hesaplanır (As = n·π·φ²/4) ve donatı, yazdıkça listenin altındaki ölçekli kesitte çizilir.
- Grafiğin üzerinde gezinince **Kesit Durumu** bölümü o noktaya göre değişir: tarafsız eksen, birim şekil değiştirme dağılımı, eşdeğer basınç bloğu ve kuvvetler. Tıklayınca nokta sabitlenir, yeniden tıklayınca bırakılır. Dokunmatik ekranda alttaki kaydırıcı kullanılabilir.
- Değer yazdıkça grafik kendiliğinden güncellenir. Ondalık ayırıcı olarak virgül de kullanılabilir.
- **Excel / CSV'den oku** düğmesi şu sütunları bekler: A = adet, B = çap φ (mm), C = x (mm); en fazla 50 satır. Başlık satırı atlanır.
- **CSV dışa aktar** N, M, c verisini, **PNG** grafiği indirir.

## Yerelde çalıştırma (geliştirici)

```powershell
python colintv5demo.py
```

```powershell
python -m http.server 8765 --directory docs
```

Sonuçlar yalnızca bilgi amaçlıdır; tasarımda kontrol edilmelidir.

## Lisans

© 2026 Tolga Yılmaz. **Tüm hakları saklıdır.** Bu yazılım açık kaynak değildir.

Resmî site kişisel, eğitim ve akademik amaçla ücretsiz kullanılabilir; sonuçlarda kaynak gösterilmesi zorunludur. Ticari kullanım yazılı izne bağlıdır. Yazılı izin olmadan kod ve arayüz kopyalanamaz, değiştirilemez, başka yerde yayımlanamaz ve türetilmiş çalışma yapılamaz.

Kaynak gösterimi: Tolga Yılmaz, *N–M Etkileşim Diyagramı v2.1.1*, 2026, https://drtolgayilmaz.github.io/column-interaction/

Ayrıntılar: [LICENSE](LICENSE).
