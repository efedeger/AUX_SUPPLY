# Auxiliary Supply — Try10, bütünleşik Bode analizi (MATLAB R2025a)

Kaynak: gönderilen Aux_Supply_Try10_Fine_Tuning.plecs, 4.7.
Önceki MATLAB Try04 modelinin yerini değiştirmez; bu klasör bağımsızdır.
Kaynak PLECS dosyasına müdahale edilmedi.

## Kullanım

ZIP'i açın, MATLAB Current Folder'ı içindeki klasöre alın. Control System Toolbox gereklidir.
Simulink, PLECS, Optimization Toolbox veya Python çalıştırmak gerekmez.

```matlab
run_aux_avg
```

Varsayılan olarak 325 V, bütün yükler %100, CTR = 0.5 / 1.25 / 6 çalışma noktaları ayrı ayrı çözülür.
Nominal çalışma noktası CTR = 1.25. Bütünleşik model frekans aralığı 1 Hz–6.5 kHz
(65 kHz flyback / 10). Yerel buck analizleri 1 Hz–50 kHz (500 kHz / 10).

Sonuçlar `analysis_results_try10` klasörüne kaydedilir. PNG ve düzenlenebilir MATLAB FIG
grafikleri, CSV tabloları ve bütün state-space modelleri MAT dosyasında saklanır.
Grafik pencerelerini açmadan hesaplamak için:

```matlab
p = aux_avg_params;
p.showFigures = false;
r = run_aux_avg(p,'Try10_nominal');
```

Burada .14 s switching simülasyonu veya frekans başına zaman simülasyonu yapılmaz.
Önce DC çalışma noktası, sonra Jacobian ve frekans cevabı hesaplanır.
Yerel buck sampled-data kontrolü de yalnızca tek periyotlu affine haritalardan oluşur.

## Fine tuning ve sweep

Bütün fiziksel değerler aux_avg_params.m içindedir. Flyback kompanzasyonu ekran görüntüsündeki
isimleriyle p.R1, p.C9, p.C1; primer RC p.R22 ve p.C10.
Örnek:
```matlab
p = aux_avg_params;
p.C1 = 15e-9; % sadece deney adayı, önerilen nihai değer değil
r = run_aux_avg(p,'Try10_C1_15n');
```

Sadece flyback kompanzasyonu karşılaştırması (hızlı, buck'lar kapalı çevrim bağlı):
```matlab
run_comp_ctr_compare
% İsteğe bağlı adaylar: her satır [R1, C9, C1] SI
p=aux_avg_params;
run_comp_ctr_compare(p,[10e3 .5e-6 1e-9;10e3 .5e-6 22e-9], 'C1_compare');
```

0.5 -> 6 CTR adımı tek Bode değildir. Her sabit CTR değerinde ayrı LTI analiz gerekir.
Line/load köşelerine de bakmak için:
```matlab
p=aux_avg_params;
p.VinList=[292.5 325 357.5];
p.loadRatioList=[.5 1];
r=run_aux_avg(p,'Try10_corner_sweep');
```
Varsayılan p.P vektöründeki her yük güç cinsindendir, [5V,3.3V,15V,Aux].
İstenirse farklı dengesiz yükler için p.P ayrı ayrı değiştirilebilir.
Aktif bölge dışında kalan DC çalışma noktaları raporlanır; sahte Bode çizilmez.

## Kaynakla eşleme

| Parametre | Kaynak değeri |
|---|---|
| Flyback | 65 kHz; max duty %48; 97:5:19:15; Lm 3.265 mH |
| Primer Rpri/Rsense/Ron | 2.66 / 3 / .001 ohm |
| Sekonder bakır R | 7.6 / 130 / 410 mOhm |
| Diyot | Vf .7 V; Ron 1 mOhm |
| Flyback 5V CLC | 1000 uF / 4.7 uH / 220 uF; ESR 13 / 50 mOhm |
| 21V ve Aux kapasiteleri | 100 uF / 47 uF; ESR 74 / 350 mOhm |
| TL431 | iç A=750, fp=2.5 kHz, 2.5 V, 0–5 V saturation |
| R18/R19, R20/R21 | 2.5k/2.5k, 120/1k ohm |
| TL431 Type-II | R1=10k, C9=500 nF, C1=22 nF |
| COMP primer | R22=220 ohm, C10=10 uF, opto Cce=10 pF, Isource=1 mA |
| Opto | Vf=1.2 V, VceSat=.3 V, CTR harici giriş |
| UCC38C4x model | CS=sat((COMP-1.4)/3,0,1) |
| 3.3 / 15 buck | AP64102_2 / AP64102_3; 500 kHz |
| Buck L / Cout / ESR | 15/33 uH; 22/22 uF; 10/10 mOhm |
| Buck Cin | her girişte 22 uF ideal (ayrı durumlar) |
| High / low FET Ron | 150 / 80 mOhm |
| Buck OTA | gm=1.5 mS; 37k + 2.7 nF seri, paralel .6 pF |
| Peak Current Controller | Islope=3.74 (V/cycle), sense=.089 V/A * iL + .25 V; duty %1–95 |
| COMP clamp | 4 V + 100 ohm; DC analizde inaktif |
| FB resistors | 3.125k/1k, 17.75k/1k; 0.8 V |
| EN resistors | 24k/10k, 134k/10k; eşik 1.18/1.09 V |
| SS | 4 uA, 10 nF, 1 V clamp; reset 100 ohm |
| CPL | [2,2,2,.316] W; I=P max(V,0)/max(V,2)^2; 10 us filtre |

EN bölücülerinin çektiği akımlar dahil. EN ve SS yalnızca DC aktif-mod koşulu olarak
kontrol edilir: Bode analizi kararlı durumda SS tamamlanmış ve EN açıkken yapılır.
Startup, brownout, relay hysteresis geçişi veya COMP reset geçişi lineer analiz değildir.
SS dinamiği aktif modda min(SS,0.8)=0.8 sabit olduğu için küçük-sinyal voltage loop'a girmez.

## Model ve Bode tanımları

### Bütünleşik 24 durumlu averaged model

Flyback manyetizasyon akımı DCM nedeniyle periyot başına sıfırlanır. Primer akımın
yükselişi seri dirençleriyle çözülür; off-time'da hangi sekonder diyotlarının
iletimde olduğu anlık yansıtılmış gerilimler ve dirençlerle bulunur ve şarj
analitik integral ile hesaplanır. 5V CLC, 21V ve Aux kapları, ESR, 22uF buck
giriş kapları, iki senkron buck L-C güç katı ve akım modülatörü, 4 filtreli CPL,
TL431/opto/primer COMP ve iki OTA kompanzasyonu aynı durum uzayındadır.

Bu, eski modelde buck'ları yalnızca CPL yapmaktan farklıdır:
i_inBuck = D*iL; giriş kapasitörleri ve buck akım kontrolü flyback'in yükünü dinamik belirler.
Buck sense rampı PLECS tanımını izler: Iref' = Iref - Islope*t/Ts. Ortalama modelde
Ipeak yaklaşık Iavg + DeltaI_on/2, DeltaI_on = D*(Vin-Vout-Ron*IL)*Ts/L.
İki senkron FET davranışı nedeniyle akımın eksiye geçişine izin verilir.

Her voltage loop return ratio, ilgili CS (flyback) ya da COMP (buck) komutu kesilerek
ve GERİYE KALAN İKİ VOLTAGE LOOP kapalı tutularak hesaplanır:
L=-returned_command/injected_command. Tüm döngüler açıkken elde edilen 3x3
return matrix ile S=(I+L)^(-1) etkileşim ölçüsü de verilir. Kapalı sistemin
tüm eigenvalue'ları minreal kullanılmadan kontrol edilir.
Döngü kazancı boyutsuzdur. Duty-to-rail V/unit duty, reference-to-rail V/V,
load-power-to-rail V/W, load-current-to-rail V/A'dır (yük akımı işareti nedeniyle
negatif çıkış empedansı; fiziksel Zout=-V/Iload). CTR-to-rail V/CTR birimidir.

Flyback DCM, sabit peak-current komutunda ideal olarak enerji/periyot Vin'den
bağımsızdır, dolayısıyla kapalı modelin Vin -> rail cevabı tam sıfırdır.
Bu, gerçek switching devrenin line transient'inin sıfır olduğunun kanıtı değildir.
Ayrı fixed-duty Vin->rail plant çizilir; giriş kapasitör, rectifier ve VCC
dinamiği kaynak PLECS'te bulunmadığından eklenmedi.

### Yerel buck sampled-data modeli

Ortalama modülatörün yüksek-frekans sınırlamasını kontrol etmek için her buck
ayrı, kendi nominal DC giriş barası AC-stiff kabul edilerek, 5 durumlu gerçek
ON/OFF affine akışlarla bir çevrim haritası kullanılır. CPL yerel lineer
yaklaşımdır; ESR, gm kompanzasyonu, 500 kHz, akım algılaması ve 3.74/cycle
ramp aynıdır. Periyodik durum çözülür; comparator turn-off olayı için
saltation Jacobian hesaplanır. Tutulan command girişinden turn-off anındaki
COMP return sinyaline örneklenmiş loop gain ve z-düzlemi kapalı kutupları çıkar.
Bu model flyback anahtarlaması ile eşzamanlı switching etkileşimi değildir.
Frekans sınırı 50 kHz (fs/10); sampled-data kutupları ayrıca kontrol edilir.

Resmi PLECS slope tanımı:
https://docs.plexim.com/plecs/5.0/components-by-category/peakcurrentcontroller/

### Oluşan grafikler

01 üç bağlı voltage-loop kazancı, CTR karşılaştırması
02 buck voltage-loop kazancı (bağlı averaged, yerel averaged ve sampled-data)
03 üç current-command -> beş rail (voltage loops açık, buck current modülatörleri aktif)
04 üç duty -> beş rail (current modülatörleri bypass)
05 üç reference -> beş rail (kapalı çevrim)
06 dört yük gücü -> beş rail (kapalı çevrim)
07 beş noktadaki ek yük akımı -> beş rail (çıkış empedansı ve cross-regulation)
08 CTR -> beş rail (kapalı çevrim)
09 DC giriş -> rail (ideal kapalı current-mode ve fixed duty plant)
10 3x3 loop etkileşimi ile kapalı kutuplar (ortak bant içindeki kutuplar gösterilir; tümü CSV'dedir)

loop_margins.csv frekans bandı içindeki bütün 0 dB ve -180 modulo 360 derece
kesişimlerini listeler. Birden çok kesişim olabilir; tek PM/GM yeterli değildir.
Bantta kesişim yoksa NaN + açıklama verir; sonsuz marj olarak yorumlamayın.
CaseIndex, operating_points.csv sırasıdır. LoopIndex=1,2,3 flyback/3.3/15.
MethodIndex=1 coupled averaged; 2 local averaged; 3 local sampled.
FRF CSV'lerinde frekans Hz, reel/imajiner bileşen ve dB/faz yer alır.
Sıfır veya sayısal taban altındaki sinyallerin fazı NaN'dır.
closed_poles.csv köklerin tamamını, local_sampled_poles.csv varsa buck z kutuplarını verir.

## Bağımsız sayısal ön kontrol, MATLAB koşusu değil

MATLAB/PLECS bu çalışma ortamında kurulu olmadığından .m dosyaları burada
çalıştırılmadı. validate_independent.py bağımsız NumPy/SciPy doğrulamasıdır:
flyback şarjını Gauss-Legendre quadrature ile (MATLAB'daki analitik integrale
alternatif) hesaplar. Yerel sampled-data event map'ini bağımsız finite
difference ile lineerleştirir. PLECS switching sonuçlarını ölçmüş değildir.
MATLAB'da `test_aux_avg` ile regresyon kontrolünü kullanıcı çalıştırabilir.

Varsayılan tam yükte independent_validation.json sonuçları:
| CTR | Flyback fc | Flyback PM | Bütünleşik ortalama kapalı kutuplar |
|---|---:|---:|---|
| 0.5 | 221 Hz | 56.6 deg | kararlı |
| 1.25 | 482 Hz | 61.5 deg | kararlı |
| 6 | 1610 Hz | 63.1 deg | kararlı |

CTR=6'da eski C1=1 nF için averaged RHP çifti yaklaşık
+1622 +/- j38977 1/s; son 22 nF ile bu çift yaklaşık -3082 +/- j32667 1/s.
Son durumda tüm kapalı averaged kutuplar sol yarı düzlemde.
Nominal 3.3V/15V local averaged PM yaklaşık 4.22/5.53 deg;
independent local sampled PM yaklaşık 4.17/5.54 deg, fc 37.8/24.8 kHz.
Küçük marjlar buck kompanzasyonunun sonraki inceleme önceliği olduğunu gösterir;
nominal kararlılık yeterli robustluk anlamına gelmez.

## Sınırlar ve doğrulama sırası

1. Kapsamı, PLECS behavioral modelinin DCM/aktif buck küçük-sinyal yaklaşımıdır.
   Flyback frozen-state approximation, özellikle 21V ideal Cin üzerindeki
   periyot içi dalgalanmayı ortalamaya alır. Valf/diyot iletim bölgelerindeki
   geçişleri, örneklemeli flyback modülatörünü ve 65/500 kHz beat'ini yakalamaz.
2. Anahtarlama periyodu yakınında tüm-system averaged model güvenilir değildir.
   6.5 kHz üstündeki buck sonuçları yerel stiff-input modelidir, bütün sistem
   sonucu değildir. Buck duty 0–1 birimsiz; 0.01 = bir yüzde puanı.
3. 3.3/15V yerel sampled model, gerçek AP64102 donanım SPICE modeli değil,
   gönderilen PLECS behavioral parametrelerine dayalıdır.
4. Fiziksel donanım öncesi switching PLECS'te bağımsız küçük-sinyal loop-gain
   ölçümü, toleranslar, yük/hat köşeleri, korumalar ve izolasyon doğrulanmalıdır.
   Bu kod 325 V donanım güvenlik/onay kontrolü değildir.
