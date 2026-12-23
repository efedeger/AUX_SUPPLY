# Try10 | Duty → Vout ve TL431 karşılaştırması

ZIP’i ayrı klasöre açıp MATLAB Current Folder olarak bu klasörü seçin. Eski klasörle karıştırmayın.
MATLAB R2025a ve Control System Toolbox yeterlidir. PLECS gerekmez.

    r = run_aux_avg;

İki pencere gösterilir ve results_duty_TL431 altına PNG ile FIG kopyaları yazılır.
Varsayılan 325 V, CTR 1.25, tam yük. Eski ZIP değiştirilmedi.

1. **01_duty_to_Vout**: Try10'un önceki 04 grafiğindeki 3 duty girişinden 5 raya 15 transfer. Her sütunda diğer duty komutları sabit; tüm akım ve gerilim komutları bypass. Birim V/birim duty (0.01 = bir yüzde puanı). Ölçüm ağının elektriksel yükü bağlı kalır. Bu bir açık çevrim güç katı cevabıdır, TL431'in kapalı çevrim regülasyon performansını buradan okumayın.
2. **02_TL431_singleC_vs_TypeII**: gri kesikli = K–REF arasında 10 µF; mavi = (10 kΩ + 500 nF seri) || 22 nF. Solda yalnız pasif K–REF empedansı (dBΩ), ortada CS komutundan kesilen flyback gerilim döngüsü (iki buck döngüsü kapalı), sağda tüm döngüler kapalı iken ΔV5/ΔCTR. Sağ tarafta daha düşük genlik, o frekanstaki CTR bozucusunun daha az çıkış sapması oluşturması demektir. Örneğin CTR 1.25'ten 1.26'ya çıkarsa ΔCTR=0.01'dir. Periyodik küçük sinyal yanıtı, 0.5 → 6 büyük adım simülasyonu değildir.

Sadece ilk grafiği görmek için:

    p=aux_avg_params; p.compareTL431=false; run_aux_avg(p);

Yüksek CTR karşılaştırması için:

    p=aux_avg_params; p.CTR=6; r=run_aux_avg(p,'CTR6');

Farklı parametreler: p.Cold, p.R1, p.C9, p.C1. İki durumda aynı primer R22=220 Ω / C10=10 µF, aynı nominal yükler ve aynı çalışma noktası kullanılır. Değişiklikler aux_avg_params.m içinde kalıcı yapılabilir.
Sadece sıfır ve ilave kutbun şeklini incelemek için p.Cold=p.C9+p.C1 ile bir kontrol deneyi yapılabilir; bu artık eski 10 µF devresi değildir.

**Ağ denklemleri**  
Zold=1/(s Cold)  
ZII=(1+s R1 C9)/(s (C9+C1) + s² R1 C9 C1)  
İki empedansta da orijinde kutup vardır. Type-II sıfırı 31.83 Hz, ikinci kutbu 755.26 Hz'dir. En büyük faz farkı 155.05 Hz'de 66.80°'dir. Primer R22-C10 kolu her ikisinde de 72.34 Hz'de bir sıfır oluşturur. Bu sayılar bütün kontrol döngüsünün kutup/sıfır listesi değildir. Tam model TL431 sonlu kazancını, optokuplörü ve LED besleme yolunu içerir.

Eski K-REF ağı 23 fiziksel durumla, Type-II 24 durumla çözüldü. Eski ağda R1=0 veya C1=0 ile sayısal tekillik oluşturmak yerine ek durum çıkarıldı. Çevrim fazı her eğride 0 dB geçişi civarında −180°'ye en yakın 360° dalında gösterilir. Grafiklerdeki marker'lar kazanç kesişimleridir. Faz marjı tek başına kararlılık garantisi değildir; tüm kapalı kutuplar r.single.closedPoles ve r.typeII.closedPoles içinde bulunur. Ek faz kesişimleri .margins alanındadır.
Averaged sistem bant sınırı 6.5 kHz. Yalnız pasif empedans eğrisi, köşe frekanslarını göstermek için bu bandın dışına uzayabilir.

**Kontrol**: Varsayılan değerlerde bağımsız Python sayısal ön kontrolü 129.9 / 481.6 Hz kesişim ve 100 Hz'de yaklaşık −14.7 dB ΔV5/ΔCTR değişimi verdi. Bu ortamda MATLAB çalıştırılmadı. MATLAB'da test_aux_avg komutu varsayılan değerleri kontrol eder. Onizleme altındaki PNG'ler aynı modelin bağımsız sayısal çizimleridir, MATLAB ekran görüntüsü değildir.
