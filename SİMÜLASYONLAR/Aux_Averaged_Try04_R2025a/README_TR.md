# Aux Supply — Try04 izole geri beslemeli averaged model

Revizyon 2: COMP–GND C8 koluna seri direnç (p.Rcomp, Ω) ve gerekirse ek vC8 durumu eklendi. Varsayılan Rcomp=0 olduğundan orijinal Try04 korunuyor.

Revizyon 1: MATLAB çalışma noktası çözücüsündeki nested-function ortak değişken hatası giderildi. Fiziksel model ve parametreler değişmedi.

MATLAB R2025a + Control System Toolbox. PLECS gerekmez. Simulink yalnızca isteğe bağlı SLX üretimi için gerekir. Önceki Try03 modelini veya PLECS dosyanızı değiştirmez.

## Hızlı kullanım

ZIP'i ayrı bir klasöre açın, MATLAB Current Folder'ı bu klasöre alın:

```matlab
run_aux_avg
```

`aux_avg_params.m` içindeki değerleri değiştirip tekrar çalıştırın. Her çalıştırmada `analysis_results` klasöründeki aynı isimli PNG, FIG, CSV ve MAT dosyaları yenilenir. Önceki koşuyu saklamak için farklı klasör verin:

```matlab
p = aux_avg_params;
p.C8 = 470e-9;
r = analyze_aux_avg(p, 'analysis_candidate');
```

Nominal ve aday kompanzasyonun loop gain eğrilerini karşılaştırın:

```matlab
p1 = aux_avg_params;
p2 = p1;
p2.C8 = 470e-9; % sadece örnek değişiklik, tavsiye edilen optimum değil
compare_aux_compensation(p1,p2);
```

## Primer kompanzasyonu: seri COMP RC (Revizyon 2)

`Rcomp`, **C8 ile seri** direncin değeridir. `Rz` ise TL431 tarafında C7 ile seri dirençtir. İki parametre birbirinden bağımsızdır. Varsayılan Rcomp=0 Ω, C8=1 µF, C7=10 µF; orijinal PLECS değerleri aynen korunur.

Önerilen ilk deneme (kesin tasarım değil):
```matlab
p=aux_avg_params;
p.Rcomp=220;
p.C8=10e-6;
p.C7=10e-6;
r=analyze_aux_avg(p,'analysis_comp_rc');
```

`run_aux_comp_rc` komutu eski ve aday modellerin tüm yedi Bode grafiğini ayrı klasörlere kaydeder, karşılaştırmalı loop-gain grafiği de açar. Aday parametrelerini bu script içinde düzenleyebilirsiniz. `test_aux_comp_rc` orijinal, 220 Ω / 10 µF, 680 Ω / 1 µF ve her iki RC ağının etkin olduğu durumu test eder.

Seri RC bağlantısında optokuplörün Cce kapasitesi COMP-GND'ye doğrudan bağlı kalır. Rcomp>0 olduğunda ek vC8 durumu ile
iRcomp=(vCOMP-vC8)/Rcomp,
dvCOMP/dt=(Isource-Ic-iRcomp)/Cce,
dvC8/dt=iRcomp/C8 hesaplanır.
Rcomp=0 durumunda eski paralel kapasiteler denklemi kullanılır.
İdeal RC empedansı Rcomp+1/(s*C8); sıfır frekansı 1/(2*pi*Rcomp*C8). Cce ile birlikte ek çok yüksek frekanslı kutup oluşur (ayrıntısı gerçek optokuplör ve kontrolcü modeliyle doğrulanmalıdır).

Bağımsız Python doğrulaması: Rcomp=220 Ω, C8=10 µF için fc≈149.50 Hz, PM≈63.74°, nominal kapalı kutuplar kararlı. Rcomp=680 Ω, C8=1 µF için fc≈474.50 Hz, PM≈69.90°, nominal kararlı. Açık çevrim RHP kutupları, çoklu kazanç marjları ve Fs/10 sınırı dikkate alınmalıdır. Sonuçlar gerçek donanım toleransları veya kalkış performansı garantisi değildir.

## Kaynakla eşleştirme

Kaynak: Aux_Supply_Try04_Isolated_Feedback.plecs (SHA256 source_sha256.txt).
- 325 V, 65 kHz, Np:Ns = 97:5:19:15, Lm=3.265 mH.
- Rpri=2.66 Ω, Rsense=3 Ω, MOS R=1 mΩ. Sekonder bakır dirençleri 7.6, 130, 410 mΩ. Diyot Vf=0.7 V, Ron=1 mΩ.
- C1/C2/C3/C4 = 1000/100/47/100 µF, ESR = 13/74/350/18 mΩ. Lf=4.7 µH, DCR=0 (kaynakta).
- CPL güçleri 4.22/2.22/0.316 W; Vmin=4/16/10 V; akım filtreleri 10 µs. Yük yasası I=P*max(V,0)/max(V,Vmin)^2.
- TL431: iç kazanç 750, fc=2.5 kHz, dahili 2.5 V referans, dahili yükselteç sınırı 0–5 V. K-REF arası C7=10 µF. Bölücü R14=R16=2.5 kΩ.
- LED R17=120 Ω, LED paralel R12=1 kΩ, Vf=1.2 V; CTR=1.25, Vce_sat=0.3 V, Cce=10 pF.
- Kontrolcü COMP tarafında 1 mA ideal akım kaynağı, C8=1 µF. CS komutu = sat((VCOMP-1.4)/3, 0, 1 V); duty en fazla %48.
- Varsayılan kompanzasyon C7 ve C8'den oluşur; C5 ve seri Rz kaynak dosyada yoktur. Rz ve C5 parametreleri ileride Type-II ağı denemek için eklendi.

## Parametreler

| MATLAB | Fiziksel konum |
|---|---|
| p.C7 | TL431 K–REF kompanzasyon kapasitesi |
| p.Rz | C7 ile seri direnç, 0 = yok |
| p.C5 | Rz+C7 koluna paralel kondansatör, 0 = yok |
| p.C8 | Primer COMP–GND RC kolundaki kapasite |
| p.Rcomp | C8 ile seri primer direnci (0 = orijinal) |
| p.CTR | Opto akım transfer oranı (1.25 = %125) |
| p.Isource | COMP akım kaynağı |
| p.R17, p.R12 | LED seri/paralel direnç |
| p.R14, p.R16 | TL431 bölücü |
| p.Pcpl, p.Gload, p.Iload | CPL (W), CRL iletkenliği (S), CCL (A); paralel |
| p.Vin | DC bara |
| p.RLf | CLC indüktörü DCR |
| p.Vref | 5 V çıkışa ölçekli TL431 referansı (gerçek entegre VREF pini değil) |

Örneğin eski direnç yükleriyle analiz:
```matlab
p = aux_avg_params;
p.Pcpl = zeros(3,1);
p.Gload = 1./[5.92;180;790];
r = analyze_aux_avg(p,'analysis_resistive');
```

## Model ve Bode

Güç katı her periyot içerisinde donmuş durumlar yaklaşımı kullanır. Primer yükselen akım, seri direnç kaybı ve üç sekonderin akım paylaşımı/demanyetizasyonu ayrı ayrı entegre edilir. Ortalama sekonder akımları CLC, çıkış kondansatörleri ve ESR'ler ile birleştirilir. CPL akımları ve TL431/COMP dinamikleri bağımsız durum olarak tutulur. LED ve bölücü akımının 5 V çıkışı yüklemesi dahil edilmiştir.

Durumlar: [vC1 vC2 vC3 vC4 iLf iCPL5 iCPL20 iCPLaux vAmp vC7 vCOMP], Rz ve C5 ikisi de pozitifse ayrıca vC5; Rcomp pozitifse en sonda vC8. Girişler: [Vin ref5 dI5 dI20 dIaux]. Son üç giriş bağımsız ek yük akımıdır (A).

`aux_avg_operating_point` DC çalışma noktasını çözer. `aux_avg_linearize` hem açık hem kapalı çevrimin sayısal Jacobian'ını yeniden hesaplar. Dış çevrim CS komutu noktasında açılır ve dönme oranı L=-Vcs_return/Vcs_injected olarak alınır; feedback'in çıkışa yüklemesi korunur. Kapalı çevrim kutupları doğrudan tam durum matrisinden hesaplanır. Böylece yalnızca kompanzasyon transfer fonksiyonunu değiştirmek yerine çalışma noktası ve tüm dinamikler yeniden hesaplanır.

Çıktılar:
1. Peak-current komutundan çıkışlara (geri besleme yüklemesi korunmuş halde)
2. İzole kontrol yolu (stiff V5 girişine göre -Vcs/V5)
3. Dış gerilim çevriminin return ratio / loop gain grafiği
4. Referanstan çıkışlara (kapalı çevrim)
5. Giriş geriliminden çıkışlara (kapalı çevrim)
6. 5 V ek yük akımından çıkışlara (kapalı çevrim)
7. 20 V ve Aux ek yük akımlarından çıkışlara (kapalı çevrim)

Frekans logaritmik, Hz cinsinden. CSV'lerde büyüklük dB ve faz derece. Yük transferlerinde birim V/A, diğerlerinde V/V. L boyutsuzdur. Tüm GM ve PM kesişimleri ayrı CSV'de, açık ve kapalı kutuplar ayrıca yazılır. Açık çevrimde RHP kutupları varsa GM/PM tek başına kararlılık ölçütü değildir; Nyquist ve kapalı çevrim kutuplarına bakılmalıdır. Negatif GM bir alt kazanç sınırına karşılık gelebilir. Varsayılan Bode sınırı Fs/10=6.5 kHz; üstündeki sonuçlar yalnızca tanısal olup güvenilir tasarım hedefi değildir.

## Kontroller ve isteğe bağlı simülasyon

```matlab
p = aux_avg_params;
checks = test_aux_avg(p);
tab = sweep_aux_avg(p); % örnek Vin / yük / CTR köşe taraması
data = simulate_aux_avg(p,'load5',0.01); % DC noktasından %1 akım adımı
mdl = build_aux_avg(p); % isteğe bağlı SLX; Simulink gerektirir
```

Köşe taramasındaki Valid=0 satırları modelin çalışma bölgesinin dışında veya çözümsüzdür; kararsızlık olarak otomatik yorumlanmamalıdır. CTR ve Vin köşeleri örnektir, parça toleransları garantisi değildir.

## Bağımsız sayısal kontrol

MATLAB çalıştırma ortamı olmadığı için MATLAB dosyaları fiilen MATLAB'da koşturulmadı. Python/NumPy/SciPy ile bağımsız nümerik integrasyon, DC nokta ve lineerleştirme kontrolü çalıştırıldı; `independent_validation.json` ve `nominal_loop_preview.png` dosyaları gerçek hesap çıktılarıdır. `validate_independent.py` bu kontrolü yeniden üretir (Python + NumPy/SciPy/Matplotlib).

Try04 nominal beklenen sonuçlar: V5≈4.99718 V, V20≈21.02352 V, Vaux≈16.45750 V, VCOMP≈3.79056 V, VCS≈0.79685 V; Ipk≈0.26562 A, D≈17.385%, demag≈50.779%, idle≈31.836%. Kapalı averaged model nominalde kararlı; yaklaşık 313.3 Hz kesişimde PM≈3.45°. Açık model 2 RHP kutup içeriyor. Yaklaşık 163 Hz'de -11.27 dB ve 7.05 kHz'de +34.36 dB faz kesişimleri tespit edildi (ikincisi Fs/10 dışında). İşaretli ve çoklu marjları doğrudan yorumlamayın. MATLAB numerik çıktılarında küçük fark olabilir. Bu sonuçlar 1 µF ile nominal çalışmanın görülmesi ancak sağlam kararlılığın henüz gösterilmemesiyle uyumludur.

## Sınırlar

Bu **DCM, küçük sinyal, çalışma noktası çevresi** modelidir. Soğuk kalkışı, doyum/UVLO/startup beslemesini, pulse skipping'i, doyumdan çıkışı, anahtarlama ripple'ını, snubber/kaçak endüktansı, gerçek TL431/opto frekans ve sıcaklık karakteristiklerini veya buck'ların ayrıntılı dinamiklerini doğrulamaz. Büyük adım veya çalışma bölgesi değişiminde PLECS switching modeline dönün. Kaynak PLECS'in ideal 1 mA COMP akım kaynağı ve dummy VREF bağlantısı aynen modellenmiştir; gerçek UC3844BN COMP kaynak/sink, VCC/UVLO ve VREF bağlantıları datasheet'e göre ayrıca modellenmelidir. Gerçek donanım için izolasyon ve koruma doğrulaması ayrıca gerekir.
