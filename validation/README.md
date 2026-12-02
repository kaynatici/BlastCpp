# blastcpp doğrulama testleri

Bu klasör, blastcpp'yi gerçek NCBI BLAST+ (`blastn`) ile **aynı skor parametreleriyle**
karşılaştıran testleri içerir. Tek komutla çalışır ve sonunda grafikli, tablolu,
tek dosyalık bir HTML rapor üretir. Rapor internet bağlantısı olmadan açılır.

```
validation/
  README.md            bu dosya
  run_validation.py    tek komut: testleri çalıştırır, results.json + report.html üretir
  suites/
    common.py          ortak yardımcılar (süre/bellek ölçümü, FASTA, mutasyon, araç çağrıları)
    sensitivity.py     1. Duyarlılık ve doğruluk
    calibration.py     2. E-değeri kalibrasyonu
    performance.py     3. Süre ve bellek
    ncbi_remote.py     4. NCBI uzak arama (gerçek servis, isteğe bağlı)
  report/render.py     HTML raporu üretir (grafikler + tablolar)
  results/<tarih>/     her çalıştırmanın çıktısı (git'e eklenmez)
```

## Gereksinimler

- Python 3.8 veya üzeri (ek paket gerekmez)
- NCBI BLAST+: `blastn`, `makeblastdb`, `blastdbcmd` PATH üzerinde olmalı
  (Ubuntu: `sudo apt-get install ncbi-blast+`, macOS: `brew install blast`)
- Derlenmiş blastcpp: `build/blastcpp` ve (NCBI testi için) `build/blastcpp_server`
- Depodaki `data/ecoli_mg1655` ve `data/lambda_phage` veritabanları. Bunlar yoksa
  duyarlılık ve performans testleri yalnızca sentetik veriyle çalışır.

Linux ve macOS'ta çalışır. Tepe bellek ölçümü `os.wait4` kullandığı için Windows'ta
WSL gerekir.

## Çalıştırma

Depo kök klasöründen:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
```

```bash
python3 validation/run_validation.py
```

Hızlı profil, sıradan bir dizüstü bilgisayarda birkaç dakika sürer. Tez için daha çok
sorgu, tekrar ve daha uzun sorgu içeren tam profil:

```bash
python3 validation/run_validation.py --full
```

Tam profil, "gap trigger kapalı" yapılandırmasının 100 kb sorgusu yüzünden 15–30 dakika
sürebilir.

NCBI'ın gerçek servisiyle uçtan uca test (NCBI kullanım koşulları bir iletişim
e-postası istediği için yalnızca açıkça verildiğinde çalışır; kuyruk nedeniyle birkaç
dakika sürer):

```bash
python3 validation/run_validation.py --ncbi-email adiniz@ornek.com
```

Diğer seçenekler:

| Seçenek | Anlamı |
|---|---|
| `--suites sensitivity,calibration` | Yalnızca seçilen testleri çalıştırır (`sensitivity`, `calibration`, `performance`, `ncbi`) |
| `--build-dir yol` | blastcpp derleme klasörü (varsayılan `build/`) |
| `--seed 123` | Rastgele tohum. Aynı tohum aynı veriyi üretir, sonuçlar tekrarlanabilir |
| `--out klasör` | Sonuçların yazılacağı yer (varsayılan `validation/results/`) |
| `--keep-workdir` | Geçici veritabanı ve sorgu dosyalarını silmez (inceleme için) |

Tüm aramalar tek iş parçacığıyla yapılır (`-num_threads 1` / `--threads 1`) ve iki
araç da aynı skor parametrelerini kullanır: ödül 2, ceza −3, boşluk açma 5, uzatma 2,
kelime boyutu 11, DUST açık.

Çalışma bitince iki dosya yazılır:

- `validation/results/<tarih>/report.html`: tarayıcıda açılan rapor
- `validation/results/<tarih>/results.json`: aynı verilerin ham hali

Her test ayrı bir alt süreçte çalışır ve her test bittikten sonra bu iki dosya yeniden
yazılır. Bir test Python'u çökertse bile (örneğin segmentation fault) yalnızca o bölüm
raporda hata olarak görünür, diğer testler devam eder ve bitmiş sonuçlar kaybolmaz.

Rapor tasarımını değiştirdikten sonra testleri yeniden çalıştırmadan raporu yeniden
üretmek için:

```bash
python3 validation/report/render.py validation/results/<tarih>/results.json
```

## Testler ne ölçüyor?

Her testte üç yapılandırma karşılaştırılır:

- **BLAST+ blastn**: referans
- **blastcpp**: varsayılan ayarlar
- **blastcpp (gap trigger kapalı)**: `--gap-trigger 0`. Gapped uzatmaya yalnızca yeterince
  güçlü ungapped hit'lerin geçmesini sağlayan eşik kapatılır. Bu, eşiğin hız ve
  duyarlılığa etkisini ayrıca görmeyi sağlar.

### 1. Duyarlılık ve doğruluk (`sensitivity.py`)

Veritabanından parçalar kesilir ve bilinen oranlarda değiştirilir: %100'den %60'a
kadar benzerlik. Farkın %90'ı tek baz değişimi, %10'u küçük ekleme/silmedir. Parçalar
rastgele iplikte (ileri veya ters tümleyen) sorgu olarak aranır. Her sorgunun gerçekte
nereden geldiği bilindiği için, bir aracın o bölgeyi **E ≤ 10⁻³** ile bulup
bulmadığı kesin olarak sayılır. Bulunan hit'in doğru diziye düşmesi ve gerçek bölgeyle
en az sorgu uzunluğunun yarısı kadar örtüşmesi gerekir.

İki veri setinde çalışır: rastgele dizilerden oluşan sentetik bir veritabanı ve
gerçek E. coli K-12 MG1655 genomu. Rapordaki bölümler:

- Benzerlik seviyesine göre bulunma oranı (çizgi grafik + tablo)
- İki aracın da bulduğu bölgelerde bit skorlarının karşılaştırması (saçılım grafiği,
  Pearson korelasyonu, ortalama fark)
- Planlanan bölge dışında kalan anlamlı hit sayısı (gerçek genomda tekrar bölgeleri
  nedeniyle sıfır olmayabilir)

### 2. E-değeri kalibrasyonu (`calibration.py`)

Rastgele sorgular rastgele bir veritabanında aranır. Burada bulunan her hit tesadüfidir.
E-değerinin tanımı gereği, E ≤ x eşiğinde sorgu başına ortalama yaklaşık x tesadüfi hit
beklenir. Grafikte köşegen bu beklentiyi gösterir:

- Köşegenin **üstü**: araç E-değerlerini olduğundan iyimser veriyor (fazla yanlış pozitif)
- Köşegenin **altı**: araç temkinli. BLAST+ da kısa dizilerde kenar etkisi nedeniyle
  biraz altta kalır, bu yüzden asıl karşılaştırma BLAST+ çizgisiyledir.

### 3. Süre ve bellek (`performance.py`)

E. coli genomundan 1 kb ile 100 kb arasında (tam profilde 400 kb'a kadar) sorgular
alınır, %90 benzerliğe değiştirilir ve aranır. Her çalıştırma için şunlar ölçülür:

- Duvar saati süresi
- İşletim sisteminin bildirdiği tepe bellek (RSS)

Veritabanı oluşturma süresi, belleği ve diskteki boyutu da ölçülür. Grafikler
logaritmik ölçeklidir. İki kat uzun sorgu için sürenin iki katına çıkması doğrusal
büyüme demektir; çizgi ne kadar dikse büyüme o kadar hızlıdır.

### 4. NCBI uzak arama (`ncbi_remote.py`, isteğe bağlı)

`blastcpp_server` geçici bir klasörde başlatılır. Lambda faj genomundan alınan 600 bp'lik
bir parça REST API üzerinden `ncbi_remote` backend'iyle NCBI'ın `ref_viruses_rep_genomes`
veritabanına gönderilir ve sonuç gelene kadar izlenir. Bu test şunları gerçek servisle
doğrular:

- NCBI ile konuşma protokolü (CMD=Put/Get)
- ZIP arşivi olarak gelen JSON2 sonuçlarının okunması
- Sonuçların API'den doğru biçimde dönmesi

E-posta adresi yalnızca bu çalıştırmanın geçici yapılandırma dosyasına yazılır,
`results.json` veya rapora eklenmez.

## Raporu okuma

- Raporun en üstündeki kutucuklar her bölümün özet değeridir.
- Grafiklerde bir noktanın üzerine gelince (veya klavyeyle odaklanınca) tam değer görünür.
- Her grafiğin altındaki **"Grafiğin verileri (tablo)"** bağlantısı aynı verileri tablo
  olarak açar.
- Renkler her grafikte aynı araca aittir: mavi BLAST+, turuncu blastcpp, yeşil gap
  trigger kapalı blastcpp. Çizgilerin sonunda araç adları ayrıca yazılıdır, yani
  renkleri ayırt etmeden de okunabilir.
- Rapor, sistemin açık veya koyu temasına uyar.
- En alttaki **Ortam** tablosu karşılaştırma için gereken bilgileri tutar: commit,
  BLAST+ sürümü, işlemci, işletim sistemi, profil ve tohum.

## Sonuçları paylaşma

Çalıştırma bitince `validation/results/<tarih>/` klasöründeki `results.json` ve
`report.html` dosyalarını paylaşmanız yeterlidir. `results.json` tüm sayıları içerir;
rapor ve tezdeki tablolar bu dosyadan yeniden üretilebilir.
