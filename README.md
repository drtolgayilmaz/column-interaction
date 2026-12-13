# N–M Etkileşim Diyagramı

Dikdörtgen betonarme kolon için N–M etkileşim diyagramı (TS500 / TBDY 2018).

- **Web sürümü:** [`docs/index.html`](docs/index.html). GitHub Pages ile yayınlanır, tüm hesap tarayıcıda yapılır.
- **Masaüstü sürümü:** [`colintv5demo.py`](colintv5demo.py). Tkinter ile yazılmıştır; numpy, pandas ve matplotlib gerekir.

İki sürüm aynı hesap modelini kullanır ve aynı sonucu verir.

## Hesap modeli

- Eşdeğer dikdörtgen beton gerilme bloğu kullanılır: derinliği k₁·c, gerilmesi k₃·f_cd. k₁ TS500'e göre hesaplanır.
- c ≤ h iken basınç yüzünde ε_cu = 0,003 alınır.
- c > h iken birim deformasyon doğrusu, basınç yüzünden h/3 derinlikteki noktada ε = 0,002 sabit kalacak şekilde döner (pivot). Saf eksenel basınçta her noktada 0,002 olur.
- Çelik elasto-plastik kabul edilir (E_s, f_yd).
- Basınç bloğu içindeki donatının yer değiştirdiği beton düşülür. Her katman, t = A_s/b kalınlığında bir şerit olarak modellenir.
- Diyagram kapalıdır. M⁺ tarafında +h/2 (üst) yüzü, M⁻ tarafında −h/2 (alt) yüzü basınçtadır.
- Çizilen sınırlar:
  - TS500: N = 0,9·f_cd·A_c
  - TBDY: N = 0,40·f_ck·A_c
  - e_min = 15 + 0,03·h (mm)
- `x` değeri kesit merkezinden ölçülür.

## Kullanım (web)

- Değer yazdıkça grafik kendiliğinden güncellenir. Ondalık ayırıcı olarak virgül de kullanılabilir.
- **Excel / CSV'den oku** düğmesi başlıksız bir dosya bekler: A sütunu = As (mm²), B sütunu = x (mm), en fazla 50 satır.
- **CSV dışa aktar** N, M, c verisini, **PNG** grafiği indirir.

## Yerelde çalıştırma

```powershell
python colintv5demo.py
```

```powershell
python -m http.server 8765 --directory docs
```

Sonuçlar yalnızca bilgi amaçlıdır; tasarımda kontrol edilmelidir.

## Lisans

[MIT](LICENSE) © 2026 Tolga Yilmaz
