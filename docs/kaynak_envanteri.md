# Grup 4 – 1. Hafta Kaynak Envanteri ve Fiziksel Parametre Çerçevesi

**Tarih:** 23 Aralık 2026  
**Grup:** Grup 4 – Hesaplamalı Jeofizik Modelleme ve İstatistik  
**Kapsam:** GPR, ERT ve EMI yöntemlerinin fiziksel ilkeleri, açık kaynak modelleme ve duyarlılık araçları, başlangıç malzeme parametre aralıkları ($\Pi = \{\varepsilon_r, \sigma, \rho, \kappa\}$), algılanabilirlik kör noktaları ve literatür boşluğu tablosu.

> **Bilimsel İlke:** Doğrulanmamış tekil sayılarla simülasyona başlanmaz; her malzeme parametresi nem, frekans ve bozunma durumuna bağlı **olasılıksal aralık** olarak tanımlanır. Simülasyon çıktıları gerçek cihaz performansı veya deneysel doğrulama yerine geçmez.

---

## 1. Yöntemlerin Fiziksel Çalışma Prensipleri ve Proje Rolleri

| Yöntem | Ölçtüğü Temel Fiziksel Büyüklük | Referans Cihaz / Parametreler | Güçlü Yönü | Temel Sınırlılığı / Kör Noktası |
|---|---|---|---|---|
| **GPR (Yer Radarı)** | Bağıl dielektrik sabiti ($\varepsilon_r$), etkin iletkenlik ($\sigma_{\text{eff}}$) ve katman arayüz yansımaları | Çok frekanslı sistemler (örn. MALÅ GX HDR: 80/160/450 MHz); modelleme bandı: **50, 100, 200, 500 MHz** | Yüksek geometrik çözünürlük ($\lambda/4 = v / 4f$); gömülü yapıların şekil/derinlik bilgisini verebilir | Islak killi/iletken zeminde yüksek sönüm ($\alpha$); frekans arttıkça çözünürlük artar ancak derinlik düşer; dikey çatlaklara duyarlılık düşüktür |
| **ERT (Elektrik Özdirenç Tomografisi)** | Doğru akım elektriksel özdirenç ($\rho = 1/\sigma_{\text{DC}}$) | 48 elektrotlu sistemler (örn. ABEM Terrameter LS 2); Wenner, Wenner–Schlumberger, Dipol–Dipol, Çoklu Gradyan | Jeolojik stratigrafiyi, anakaya oluğunu ve iletken/dirençli kuşakları haritalar | Ters çözüm tek değildir; kuru ahşap, bitüm, hava boşluğu, sağlam kireçtaşı ve taş duvar **aynı yüksek özdirenç** bölgesinde çakışır (*equifinality*) |
| **EMI (Elektromanyetik İndüksiyon)** | Görünür elektriksel iletkenlik ($\text{EC}_a$, quadrature) ve manyetik duyarlılık ($\kappa_a$, in-phase) | Çoklu bobinli FDEM (örn. DUALEM-421S: ~9 kHz; 0,5 / 1,0 / 1,6 / 2,0 / 3,2 / 6,4 m eşdeğer derinlik) | Geniş alanlarda hızlı tarama; zemin iletkenliğini haritalayarak **GPR sönümünü önceden kestirir**; in-phase kanalıyla modern metali ayıklamaya yardım eder | Dirençli gömülü ahşap hedeflerde kontrastı ERT'den zayıftır; iletken killi zeminde 4 m bobinlerde Düşük İndüksiyon Sayısı (**LIN**) yaklaşımı bozulur ($\sigma > 18\text{ mS/m}$ için $\beta > 0{,}1$) |

### Temel Fiziksel İlişkiler (GPR Sönümü ve Yansıma)
GPR frekanslarında (50–500 MHz) etkin iletkenlik yalnızca DC iyonik iletimden değil, yüksek frekanslı dipoler gevşeme kaybından da etkilenir:

$$\sigma_{\text{eff}}(\omega) = \sigma_{\text{DC}} + \omega \varepsilon_0 \varepsilon_r''(\omega), \qquad R = \frac{\sqrt{\varepsilon_{r,\text{zemin}}} - \sqrt{\varepsilon_{r,\text{hedef}}}}{\sqrt{\varepsilon_{r,\text{zemin}}} + \sqrt{\varepsilon_{r,\text{hedef}}}}$$

Bu nedenle ERT/EMI'den ölçülen $\rho = 1/\sigma_{\text{DC}}$ değeri, yüksek frekanslı GPR sönümünden sistematik biçimde ayrışır.

---

## 2. Seçilen Açık Kaynak Modelleme ve İstatistik Araçları

| Araç | Alan / Yöntem | Sayısal Yöntem | Kullanım Amacı | Doğrulanmış Temel Kaynak (DOI) |
|---|---|---|---|---|
| **gprMax** | GPR | 3B/2B FDTD (Yee grid, PML, Debye dağılımı, GPU/Cython) | 50–500 MHz sentetik A-scan/B-scan, dielektrik/nem/derinlik taraması, anten ve heterojen zemin etkileri | Warren, Giannopoulos & Giannakis (2016) — [10.1016/j.cpc.2016.08.020](https://doi.org/10.1016/j.cpc.2016.08.020) |
| **pyGIMLi** | ERT (DC Özdirenç) | Yapılandırılmamış üçgen/tetrahedral mesh (FEM/FVM, Gmsh/TetGen) | 2B/3B ERT ileri modelleme, farklı elektrot dizilimleri (WS, DD, GD) ve bloklu ($\ell_1$) ters çözüm | Rücker, Günther & Wagner (2017) — [10.1016/j.cageo.2017.07.011](https://doi.org/10.1016/j.cageo.2017.07.011) |
| **SimPEG** | ERT & EMI (FDEM) | Sonlu hacimler (Tensor/OcTree mesh), tam doğrusal olmayan Maxwell çözücü | Çoklu bobinli EMI (DUALEM-421S) ileri modelleme (LIN dışı rejim ve bobin yüksekliği dahil) ve çoklu fizik entegrasyonu | Cockett et al. (2015) — [10.1016/j.cageo.2015.09.015](https://doi.org/10.1016/j.cageo.2015.09.015); Heagy et al. (2017) — [10.1016/j.cageo.2017.06.018](https://doi.org/10.1016/j.cageo.2017.06.018) |
| **SALib** | Duyarlılık Analizi | Latin Hiperküp (LHS), Morris eleme, Sobol varyans ayrıştırması | Pahalı simülasyonlarda baskın parametrelerin ve etkileşimlerin (örn. kil × nem × derinlik) belirlenmesi | Herman & Usher (2017) — [10.21105/joss.00097](https://doi.org/10.21105/joss.00097) |
| **scikit-learn / SciPy** | İstatistik & Doğrulama | Bayesçi hipotez karşılaştırma, kopula/hiyerarşik bağımlılık, PR-AUC, ROC-AUC, FDR | H1–H0–H2 ayrımı, sensörler arası bağımlılığın modellenmesi ve düşük ön olasılıkta yanlış alarm (FDR/PPV) kontrolü | Benjamini & Hochberg (1995); Saito & Rehmsmeier (2015) — [10.1371/journal.pone.0118432](https://doi.org/10.1371/journal.pone.0118432) |

*(Not: `pyGIMLi` ve `SimPEG` araçlarının ERT/EMI için pratik uygunluğu 2. haftada yapılacak küçük ölçekli doğrulama denemeleriyle teyit edilecektir.)*

---

## 3. Başlangıç Fiziksel Parametre Aralıkları ($\Pi = \{\varepsilon_r, \sigma, \rho, \kappa\}$)

Makinece okunabilir tam parametre tanımları [`params/material_priors.yaml`](../params/material_priors.yaml) dosyasında tutulmaktadır. Aşağıdaki özet, literatürde doğrulanan aralıkları ve bilgi boşluklarını gösterir:

| Hipotez & Malzeme Durumu | $\varepsilon_r$ (50–500 MHz) | $\sigma_{\text{DC}}$ (mS/m) | $\rho_{\text{DC}}$ ($\Omega\cdot\text{m}$) | Hacimsel $\kappa$ (SI) | Kritik Notlar (Nem / Anizotropi / Belirsizlik) |
|---|---|---|---|---|---|
| **H1: Kuru korunmuş ahşap** (%0–15 nem) | 1,8 – 3,4 | $10^{-13}$ – $10^{-2}$ | $10^{5}$ – $10^{16}$ | $-8\times 10^{-6}$ – $-3\times 10^{-6}$ | Lif yönüne bağlı anizotropi: $\varepsilon_{r,\parallel}$, $\varepsilon_{r,\perp}$'den %20–50 yüksek |
| **H1: Nemli / suya doygun ahşap** (%30 FSP – >%200) | 2,6 – 4,1 (FSP); 12 – 44 (doygun) | 0,1 – 20+ | 50 – 10.000 | $-1{,}1\times 10^{-5}$ – $-7\times 10^{-6}$ | %30 lif doygunluk noktası (FSP) üstünde serbest su $\varepsilon_r$'yi hızla yükseltir |
| **H1: Çürümüş / bozunmuş ahşap** (mantar çürümesi) | 14 – 44 (ıslak); 1 – 4 (kuru oyuk) | 10 – 85+ (ıslak); <1 (kuru) | 12 – 100 (ıslak); $>10^3$ (kuru) | $-9\times 10^{-6}$ – $10^{-3}$ | Kahverengi çürüme katyonları serbest bırakarak elektriksel direnci ~%86 düşürür |
| **H1: Mineralize / topraklaşmış ahşap izi** | 4 – 9 (silis/kalsit); 10 – 30 (organik toprak izi) | 0,5 – 200+ | 5 – 2.000+ | $-1{,}5\times 10^{-5}$ – $2\times 10^{-3}$ | Doğrudan 50–500 MHz arkeolojik lab verisi sınırlıdır; çevre zeminle kontrast hızla kaybolur |
| **H1: Kömürleşmiş ahşap** ($350\text{–}1000\,^\circ\text{C}$) | 2 – 5 (kuru); $>500\,^\circ\text{C}$ keskin artış | <1 ($<500\,^\circ\text{C}$); $10^3\text{–}10^6$ (yüksek T) | $10^{-3}$ – $>10^3$ | $\approx -10^{-5}$ (saf); kül/Fe matriste çok yüksek | $500\text{–}600\,^\circ\text{C}$ grafitizasyon eşiğinde iletkenlik sıçrar; parçalı gömülmede süreklilik azalır |
| **H1: Bitüm / zift kaplı ahşap** | 2,0 – 4,0 (kuru); 6 – 10 (ıslak) | $10^{-6}$ – $10^{-4}$ | $10^{7}$ – $10^{9}$ | $-10^{-5}$ – $-3\times 10^{-6}$ | mm–cm kalınlık 50–500 MHz çözünürlüğü altındadır; ancak içteki ahşabı kuru ve yalıtkan tutar |
| **H0: Kuru sağlam kireçtaşı** | 4 – 9 (medyan ~7,5–8,3) | 0,01 – 2,0 | 500 – 10.000+ | $-1{,}3\times 10^{-5}$ – $10^{-4}$ | Çok düşük sönüm ($\alpha \approx 0{,}31\text{ dB/m}$); 100 MHz altında derin GPR nüfuzu |
| **H0: Islak / doygun kireçtaşı** | 7 – 15 | 1 – 17 | 60 – 1.000 | $-1{,}3\times 10^{-5}$ – $10^{-4}$ | Nemli ahşapla dielektrik kontrastı daraltır |
| **H0: Çatlaklı epikarst** (hava / kil dolgulu) | 3 – 7 (hava); 10 – 25+ (kil/su) | 0,2 – 2 (hava); 20 – 100 (kil/su) | 10 – 50 (kil); 500 – 5.000+ (hava) | $-1{,}3\times 10^{-5}$ – $10^{-3}$ | Yoğun GPR saçılma gürültüsü (clutter) üretir |
| **H0: Hava dolgulu karstik boşluk** | 1,0 | $\approx 0$ | $\to \infty$ (ERT'de $>10^4$) | $\approx 0$ | Güçlü pozitif GPR yansıması ve aşırı yüksek ERT özdirenci (kuru ahşap/bitümle karışır) |
| **H0: Kuru killi toprak / dolgu** | 3 – 10 | 2 – 50 | 20 – 100+ | $-5\times 10^{-5}$ – $2\times 10^{-3}$ | Kil yüzey iletimi (CEC) düşük nemde bile kayıp oluşturur |
| **H0: Islak killi toprak / dolgu** | 15 – 40 | 50 – 1.000+ (tipik 100–300) | 0,5 – 20 | $10^{-4}$ – $2\times 10^{-3}$ | **Baskın GPR engelleyicisi:** $\alpha \approx 31\text{–}88\text{ dB/m}$, sinyali ~0,5–1,0 m altında söndürür |
| **H0: Kumlu / çakıllı kolüvyon** | 2,8 – 6 (kuru); 12 – 30 (doygun) | 0,1 – 2 (kuru); 1 – 100 (doygun) | 10 – 10.000 | $-1{,}5\times 10^{-5}$ – $10^{-3}$ | 250–500 MHz'de iri çakıllar şiddetli saçılma gürültüsü üretir |
| **H0: Modern gömülü metal (demir/çelik)** | PEC sınırı ($|R| \to 1$, faz terslenmesi) | Metalik iletken ($\sigma \to \infty$) | $\to 0$ | $1$ – $100+$ (ferromanyetik) | Çok güçlü GPR hiperbolü, ERT kısa devresi, keskin EMI in-phase anomalisi |
| **H2: Taş duvar / temel** | 4 – 10 | 0,2 – 20 | 50 – 5.000+ | $-1{,}3\times 10^{-5}$ – $10^{-4}$ | Doğrusal geometri GPR'da ipucu verir; ERT'de kuru ahşap ve kireçtaşıyla örtüşür |
| **H2: Diğer ahşap / kök / turba yapıları** | 11 – 27 (kök); 40 – 70 (turba) | 5 – 100 | 10 – 200+ | $-9\times 10^{-6}$ – $10^{-3}$ | Kalın ağaç kökleri yapısal kiriş benzeri GPR hiperbolleri oluşturabilir |

### Başlıca 4 Kör Nokta ve Eşsonuçluluk (Equifinality) Rejimi
1. **Homojenleşme ve Kontrast Çöküşü (T1-C benzeri):** Islak/topraklaşmış ahşabın ($\varepsilon_r \approx 16\text{–}22$) ıslak kil/kum dolgusuyla ($\varepsilon_r \approx 18\text{–}25$) neredeyse sıfır yansıma kontrastına ($|R| \approx 0{,}02\text{–}0{,}03$) düşmesi. *(Saha örneği: Norveç Gjellestad Viking gemisinde çürümüş gövde parlak yansıtıcı değil, sönümleyici bir bölge olarak izlenebilmiştir.)*
2. **İletken Örtü Sönüm Sınırı:** Kuru/bitümlü ahşap üstünde ıslak kil tabakası ($\sigma = 100\text{–}300\text{ mS/m}$) bulunduğunda güçlü arayüz kontrastına ($R \approx +0{,}49$) rağmen 1 m derinlikte iki yönlü ohmik kayıp 62–176 dB'ye ulaşarak GPR sinyalini yok eder; ERT akımı üst kilde yatay akar; EMI'de LIN bozulur.
3. **Kurak Düşük Kontrast ve Çakıl Saçılması:** Kuru ahşap ($\varepsilon_r \approx 2{,}2\text{–}3{,}5$) kuru çakıllı/kumlu kolüvyonda ($\varepsilon_r \approx 3{,}5\text{–}5{,}0$) zayıf yansıma verir ($R \approx +0{,}07$) ve çakıl saçılması altında kaybolur.
4. **Dirençli / İletken Eşsonuçluluk:** Kuru ahşap/bitüm, hava dolu karstik boşluk, sağlam kireçtaşı ve taş duvarın tümü ERT'de yüksek özdirençli anomali verir; ıslak çürük ahşap ise killi karst çatlaklarıyla (10–50 $\Omega\cdot\text{m}$) çakışır.

---

## 4. Literatür Karşılaştırma ve Bilimsel Boşluk Tablosu (3 Sütunlu)

| Literatürdeki Yaklaşım (Yazar, Yıl, DOI) | Sınırlılığı | Bu Projenin / Grubun Katkısı |
|---|---|---|
| **Fediuk et al. (2020)**, [10.3390/geosciences10040146](https://doi.org/10.3390/geosciences10040146): Göl ortamında ahşap cisimlerin GPR ve jeoelektrik parametre/kontrast analizi | Yalnızca sağlam modern meşe/ladin küpleri ve basit homojen kum/kil ortamları; mantar çürümesi, mineralizasyon, bitüm ve çatlaklı karst yok | Parametre dağılımlarını tüm bozunma spektrumuna (kuru, ıslak, çürümüş, mineralize, kömürleşmiş, bitümlü) ve heterojen karstik ortama genişletmek |
| **Gustavsen et al. (2020)**, [10.15184/aqy.2020.39](https://doi.org/10.15184/aqy.2020.39): Gjellestad Viking gemisinin yüksek çözünürlüklü 3B GPR ile keşfi | Tek sensörlü ve niteliksel zaman-dilimi yorumuna dayanır; ileri model belirsizlik analizi ve yanlış alarm kalibrasyonu yoktur | Bozunmuş/organik iz halindeki gövdelerin sönümleyici imzasını nicel ileri modellere ve olasılıksal H1/H0/H2 sınıflandırmasına dahil etmek |
| **Giannakis et al. (2016)**, [10.1109/JSTARS.2015.2468597](https://doi.org/10.1109/JSTARS.2015.2468597): Debye dağılımı, Peplinski karışımı, fraktal pürüzlülük ve gerçekçi antenli 3B `gprMax` çerçevesi | 1,2–2,0 GHz bandında sığ cm ölçekli mayınlara odaklı; yüksek hesaplama maliyeti (~2 saat/iz) | 50–500 MHz arkeolojik derinliklere (1–5 m), anizotropik ahşap ve karstik zemin senaryolarına uyarlanmış verimli 2B/3B `gprMax` test seti kurmak |
| **Tao et al. (2022)**, [10.1002/vzj2.20172](https://doi.org/10.1002/vzj2.20172): Karst kritik bölgesinde 100/500 MHz GPR ve 2B ERT ortak modellemesi | Görsel/niteliksel entegrasyon kullanır; dikey toprak dolgulu çatlaklarda GPR körlüğünü raporlasa da olasılıksal hipotez testi kurmaz | GPR ve ERT ileri modellerini EMI iletkenlik önseliyle birleştirerek H1 (ahşap) vs. H0 (karst çatlağı/boşluğu) ayrımını nicelleştirmek |
| **Zhou et al. (2002)**, [10.1007/s00254-002-0594-z](https://doi.org/10.1007/s00254-002-0594-z): Karst boşluklarında Wenner, Schlumberger ve Dipol–Dipol ERT dizilimlerinin karşılaştırılması | 2B kesitlerle sınırlı; 3B profil dışı karst artefaktlarını ve hava boşluğu–ahşap–taş duvar eşsonuçluluğunu ele almaz | `pyGIMLi`/`SimPEG` ile çoklu dizilimlerin (WS, DD) H1/H0/H2 kontrast ve yanlış sınıflandırma sınırlarını sayısal olarak test etmek |
| **Dabas et al. (2016)**, [10.1002/arp.1535](https://doi.org/10.1002/arp.1535): Dirençli arkeolojik hedeflerde DUALEM-421S EMI performans testi | EMI'nin dirençli yapılarda DC özdirence göre çok zayıf kontrast verdiğini gösterir; çoklu sensör olasılıksal birleştirme yapmaz | EMI modellemesini doğrudan ahşap tespiti yerine **zemin iletkenliği / GPR sönüm önseli** ve ortak çevresel değişken (nem/kil) kestirimi olarak konumlandırmak |
| **Christiansen et al. (2016)**, [10.3390/rs8121022](https://doi.org/10.3390/rs8121022): DUALEM-421S verilerinde LIN yerine tam doğrusal olmayan Maxwell ters çözümü | 1B yatay katmanlı yer modeliyle sınırlıdır; yanal karstik kil ceplerinin 3B bozucu etkisini içermez | İletken zeminde LIN bozulmasını dikkate alan `SimPEG` ileri modellemesi ile bobin geometrisi/yüksekliği ve kontrast duyarlılığını incelemek |
| **Wainwright et al. (2014)**, [10.1016/j.cageo.2013.06.006](https://doi.org/10.1016/j.cageo.2013.06.006): Pahalı yeraltı modellerinde Morris eleme + varyans tabanlı küresel duyarlılık analizi | Tek fizik (hidrojeoloji) ve bağımsız girdi varsayımıyla sınırlıdır | `SALib` ile LHS + Morris/Sobol analizini fiziksel olarak ilişkili zemin/hedef değişkenleriyle GPR–ERT–EMI algılanabilirlik çıktılarına uygulamak |
| **Zhao et al. (2023)**, [10.1016/j.ress.2023.109176](https://doi.org/10.1016/j.ress.2023.109176): Tam dalga GPR belirsizlik analizi için vekil (surrogate) model ile hızlandırılmış Sobol analizi | Tek sensörlü basitleştirilmiş GPR senaryosuna odaklı; ERT/EMI ve arkeolojik alternatif hipotezleri içermez | Az sayıda yüksek maliyetli ileri simülasyonla baskın belirsizlik faktörlerini (derinlik, nem, kil, kontrast) belirleyen tekrarlanabilir deney tasarımı kurmak |
| **Kvamme (2006)**, [10.1002/arp.268](https://doi.org/10.1002/arp.268): Çoklu arkeojeofizik verilerin görsel, cebirsel ve ampirik Bayes entegrasyonu | İşlenmiş 2B haritalar üzerinde çalışır; ileri fizik modeli yoktur ve ortak zemin nemi/kil kaynaklı sensör bağımlılığını düzeltmez | Sensör bağımlılığını (ortak nem/kil etkisi) açıkça hesaba katan ve çifte sayımı önleyen Bayesçi hipotez karşılaştırma şeması tasarlamak |
| **Brunetti et al. (2017)**, [10.1016/j.advwatres.2017.02.006](https://doi.org/10.1016/j.advwatres.2017.02.006): Yeraltı kavramsal modellerinde GPR verisiyle Bayes faktörü model seçimi | Tek sensör ve ışın tabanlı (ray-based) seyahat süresi modeline dayanır | Üçlü hipotez (H1, H0, H2) karşılaştırmasını çoklu sensör verisine genişletip önsele duyarlılık ve Bayes faktörü raporlaması geliştirmek |
| **Iyengar et al. (2011)**, [10.1109/TSP.2011.2105483](https://doi.org/10.1109/TSP.2011.2105483): Bağımlı heterojen sensörler için parametrik kopula tabanlı hipotez testi | İkili sinyal işleme tespitiyle sınırlı; mekânsal kümeleme ve düşük ön olasılıkta (base-rate) FDR/PPV kontrolünü kapsamaz | Bağımlı sensör olabilirlik yapısını bağımsız doğrulama protokolü, PR-AUC ve yanlış alarm kontrolü (FPR/FDR/PPV) ile birleştirmek |

---

## 5. Doğrulanmış Temel Kaynakça

- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
- Brunetti, C., Linde, N., & Vrugt, J. A. (2017). Bayesian model selection in hydrogeophysics: Application to conceptual subsurface models of the South Oyster Bacterial Transport Site, Virginia, USA. *Advances in Water Resources*, 102, 127–141. https://doi.org/10.1016/j.advwatres.2017.02.006
- Christiansen, A. V., Pedersen, J. B., Auken, E., Søe, N. E., Holst, M. K., & Kristiansen, S. M. (2016). Improved geoarchaeological mapping with electromagnetic induction instruments from dedicated processing and inversion. *Remote Sensing*, 8(12), 1022. https://doi.org/10.3390/rs8121022
- Cockett, R., Kang, S., Heagy, L. J., Pidlisecky, A., & Oldenburg, D. W. (2015). SimPEG: An open source framework for simulation and gradient based parameter estimation in geophysical applications. *Computers & Geosciences*, 85(A), 142–154. https://doi.org/10.1016/j.cageo.2015.09.015
- Dabas, M., Anest, A., Thiesson, J., & Tabbagh, A. (2016). Slingram EMI devices for characterizing resistive features using apparent conductivity measurements: Check of the DualEM-421S instrument and field tests. *Archaeological Prospection*, 23(3), 165–180. https://doi.org/10.1002/arp.1535
- Doolittle, J. A., & Brevik, E. C. (2014). The use of electromagnetic induction techniques in soils studies. *Geoderma*, 223–225, 33–45. https://doi.org/10.1016/j.geoderma.2014.01.027
- Fediuk, A., Wilken, D., Wunderlich, T., & Rabbel, W. (2020). Physical parameters and contrasts of wooden objects in lacustrine environment: Ground penetrating radar and geoelectrics. *Geosciences*, 10(4), 146. https://doi.org/10.3390/geosciences10040146
- Giannakis, I., Giannopoulos, A., & Warren, C. (2016). A realistic FDTD numerical modeling framework of ground penetrating radar for landmine detection. *IEEE JSTARS*, 9(1), 37–51. https://doi.org/10.1109/JSTARS.2015.2468597
- Gustavsen, L., Gjesvold, P. E., Gundersen, S. M., Hinterleitner, A., Nau, E., & Paasche, K. (2020). Gjellestad: A newly discovered 'central place' in south-east Norway. *Antiquity*, 94(378), 1520–1537. https://doi.org/10.15184/aqy.2020.39
- Heagy, L. J., Cockett, R., Kang, S., Rosenkjaer, G. K., & Oldenburg, D. W. (2017). A framework for simulation and inversion in electromagnetics. *Computers & Geosciences*, 107, 1–19. https://doi.org/10.1016/j.cageo.2017.06.018
- Herman, J., & Usher, W. (2017). SALib: An open-source Python library for sensitivity analysis. *Journal of Open Source Software*, 2(9), 97. https://doi.org/10.21105/joss.00097
- Iyengar, S. G., Varshney, P. K., & Damarla, T. (2011). A parametric copula-based framework for hypothesis testing using heterogeneous data. *IEEE Transactions on Signal Processing*, 59(5), 2308–2319. https://doi.org/10.1109/TSP.2011.2105483
- Jol, H. M. (Ed.). (2009). *Ground Penetrating Radar: Theory and Applications*. Elsevier. https://doi.org/10.1016/B978-0-444-53348-7.X0001-4
- Kvamme, K. L. (2006). Integrating multidimensional geophysical data. *Archaeological Prospection*, 13(1), 57–72. https://doi.org/10.1002/arp.268
- Loke, M. H., Chambers, J. E., Rucker, D. F., Kuras, O., & Wilkinson, P. B. (2013). Recent developments in the direct-current geoelectrical imaging method. *Journal of Applied Geophysics*, 95, 135–156. https://doi.org/10.1016/j.jappgeo.2013.02.017
- Morris, M. D. (1991). Factorial sampling plans for preliminary computational experiments. *Technometrics*, 33(2), 161–174. https://doi.org/10.1080/00401706.1991.10484804
- Rücker, C., Günther, T., & Wagner, F. M. (2017). pyGIMLi: An open-source library for modelling and inversion in geophysics. *Computers & Geosciences*, 109, 106–123. https://doi.org/10.1016/j.cageo.2017.07.011
- Saito, T., & Rehmsmeier, M. (2015). The Precision-Recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLoS ONE*, 10(3), e0118432. https://doi.org/10.1371/journal.pone.0118432
- Schmidt, A., Linford, P., Linford, N., David, A., Gaffney, C., Sarris, A., & Fassbinder, J. (2015). *EAC Guidelines for the Use of Geophysics in Archaeology: Questions to Ask and Points to Consider*. EAC Guidelines 2.
- Sobol', I. M. (2001). Global sensitivity indices for nonlinear mathematical models and their Monte Carlo estimates. *Mathematics and Computers in Simulation*, 55(1–3), 271–280. https://doi.org/10.1016/S0378-4754(00)00270-6
- Tao, M., Chen, X., Cheng, Q., & Binley, A. (2022). Evaluating the joint use of GPR and ERT on mapping shallow subsurface features of karst critical zone in southwest China. *Vadose Zone Journal*, 21(1), e20172. https://doi.org/10.1002/vzj2.20172
- Wainwright, H. M., Finsterle, S., Jung, Y., Zhou, Q., & Birkholzer, J. T. (2014). Making sense of global sensitivity analyses. *Computers & Geosciences*, 65, 84–94. https://doi.org/10.1016/j.cageo.2013.06.006
- Warren, C., Giannopoulos, A., & Giannakis, I. (2016). gprMax: Open source software to simulate electromagnetic wave propagation for ground penetrating radar. *Computer Physics Communications*, 209, 163–170. https://doi.org/10.1016/j.cpc.2016.08.020
- Zhao, Y., Cheng, X., Zhang, T., Wang, L., Shao, W., & Wiart, J. (2023). A global–local attention network for uncertainty analysis of ground penetrating radar modeling. *Reliability Engineering & System Safety*, 234, 109176. https://doi.org/10.1016/j.ress.2023.109176
- Zhou, W., Beck, B. F., & Adams, A. L. (2002). Effective electrode array in mapping karst hazards in electrical resistivity tomography. *Environmental Geology*, 42(8), 922–928. https://doi.org/10.1007/s00254-002-0594-z

*(Daha geniş 70+ referanslı tam İngilizce literatür derlemesi için bkz. [`docs/literature_review_en.md`](literature_review_en.md).)*
