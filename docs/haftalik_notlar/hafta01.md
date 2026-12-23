# Grup 4 – 1. Hafta İlerleme Notu (20–26 Aralık 2026)

**Grup:** Grup 4 – Hesaplamalı Jeofizik Modelleme ve İstatistik  
**Hafta Odağı:** Kurulum ve kaynak envanteri  
**Tarih:** 23 Aralık 2026

---

## 1. Bu Hafta Tamamlananlar

1. **Çalışma Deposu ve Klasör Standardı Oluşturuldu (`subsurface-sensing-sim`):**
   - Proje standartlarına uygun olarak kod (`src/gpr/`, `src/ert_emi/`, `src/stats/`), parametre (`params/`), dokümantasyon (`docs/`), dokunulmaz ham veri (`raw_data/`) ve Git dışı büyük çıktılar (`outputs/`) klasörleri ayrıldı.
   - Büyük simülasyon çıktıları (`outputs/`, `*.out`, `*.vti`, `*.h5`, `*.vtk`) `.gitignore` ile hariç tutuldu.
2. **Ortak Python/Conda Ortam Tarifi Hazırlandı (`environment.yml`):**
   - Windows'ta `pyGIMLi` ve `gprMax` uyumluluğu gözetilerek Python 3.11 tabanlı izole Conda ortamı (`subsurface-sim`) tanımlandı (`pygimli`, `simpeg`, `salib`, `scikit-learn`, `numpy`, `scipy`, `h5py`, `cython`, `matplotlib`).
   - Kurulum süreci başlatıldı; tamamlanmasını takiben `gprMax` kurulumu ve tek satırlık paket doğrulama testleri yapılacaktır.
3. **Kaynak Envanteri ve Başlangıç Parametre Çerçevesi Hazırlandı:**
   - [`docs/kaynak_envanteri.md`](../kaynak_envanteri.md) içinde GPR, ERT ve EMI yöntemlerinin fiziksel ilkeleri, açık kaynak araçların (gprMax, pyGIMLi, SimPEG, SALib) doğrulanmış DOI'li referansları, 4 ana algılanabilirlik kör noktası (*equifinality* / sönüm sınırları) ve 12 çalışmalık **3 sütunlu literatür boşluğu tablosu** oluşturuldu.
   - Simülasyon kodlarının doğrudan okuyabilmesi için H1, H0 ve H2 malzeme parametre aralıkları ($\Pi = \{\varepsilon_r, \sigma, \rho, \kappa\}$) [`params/material_priors.yaml`](../../params/material_priors.yaml) dosyasına aktarıldı.
   - Tam İngilizce literatür derlemesi [`docs/literature_review_en.md`](../literature_review_en.md) dosyasında arşivlendi.

---

## 2. Grup İçi Görev Paylaşımı (Planlanan)

| Kol | Sorumluluk Alanı | 1.–2. Hafta Hedefi |
|---|---|---|
| **Kol A (GPR + Duyarlılık)** | `gprMax` kurulumu ve GPR ileri modellemesi; 5. haftada LHS + Morris/Sobol (`SALib`) | `gprMax` kurulumu + doğrulama testi; 2. haftada ilk 2B A-scan/B-scan denemesi |
| **Kol B (ERT/EMI + İstatistik)** | `pyGIMLi` / `SimPEG` kurulumu ve ERT/EMI modellemesi; 6.–7. haftada H1–H0–H2 Bayesçi şema ve doğrulama metrikleri | `pyGIMLi` ve `SimPEG` kurulum testi; 2. haftada küçük ölçekli ERT/EMI aracı karşılaştırması |

---

## 3. Tespit Edilen Temel Riskler ve Teknik Notlar

- **İletken kil örtüsü riski:** Islak kil ($\sigma = 100\text{–}300\text{ mS/m}$) hem GPR sinyalini hızla söndürmekte hem de DUALEM-421S'in 4 m bobininde Düşük İndüksiyon Sayısı (LIN) yaklaşımını bozmaktadır; bu yüzden EMI'de tam doğrusal olmayan Maxwell modellemesi (`SimPEG`) gereklidir.
- **Eşsonuçluluk (Equifinality):** Kuru/bitümlü ahşap, hava dolgulu karstik boşluk, sağlam kireçtaşı ve taş duvar ERT'de yüksek özdirençli anomali üreterek çakışmaktadır; tek sensörle kesin sınıflandırma mümkün değildir.
- **Sensörler arası bağımlılık:** Zemin nemi ve kil oranı GPR, ERT ve EMI'yi eşzamanlı etkilediği için Bayesçi modelde koşullu bağımsızlık (Naive Bayes) varsayımı yapılmayacaktır.

---

## 4. Bir Sonraki Hafta Planı (2. Hafta: 27 Aralık – 2 Ocak)

- `subsurface-sim` Conda ortamında `gprMax`, `pyGIMLi`, `SimPEG` ve `SALib` kurulumlarının tamamlanıp doğrulanması.
- **GPR araç denemesi:** `gprMax` ile homojen kireçtaşı/dolgu içinde basit parametrik hedef (kutu/silindir) için ilk 2B A-scan ve B-scan testinin çalıştırılması.
- **ERT/EMI araç denemesi:** `pyGIMLi` ve `SimPEG` ile küçük 2B özdirenç / 1B FDEM testinin çalıştırılıp uygun araç seçiminin netleştirilmesi.

---

## 5. Koordinasyona / Ders Toplantısına Sorular

1. Tüm gruplar için ortak koordinat sistemi ve dosya isimlendirme standardı netleştiğinde Grup 4'ün `params/` ve `outputs/` şemasına uyarlanacaktır — şimdilik beklenen özel bir isimlendirme kuralı var mı?
2. Grup 4'ün ilk 4 haftada bağımsız üreteceği basit parametrik geometriler için (Grup 3 öncesi) önerilen tipik derinlik ve kesit boyut aralığı nedir? (Örn. 1–5 m derinlik, 0,5–3 m kesit kalınlığı uygun mudur?)
