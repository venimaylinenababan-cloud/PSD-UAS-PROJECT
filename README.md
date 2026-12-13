# Analisis Komparatif Metode ADC Level-Crossing dan Uniform Sampling pada Sinyal Elektrokardiogram (EKG) Berdasarkan Kualitas Rekonstruksi dan Efisiensi Kompresi Data

Proyek UAS **Digital Signal Processing (DSP)**, Program Studi S1 Sains Data, FMIPA, Universitas Negeri Surabaya, Tahun Akademik 2026/2027.
Topik: **4. Digital-to-Analog Conversion (DAC) dan Analog-to-Digital Conversion (ADC)**. Sinyal EKG nyata dipakai sebagai data uji.

- Kelompok: 1
- Anggota: Veni Mayline Nababan (25031554197), Tabrizzi Aqlia (25031554008), Citra Fanysa (25031554015)
- Video penjelasan: https://youtu.be/D6G_Uudcf_0?si=-7jgOfUOmJ-_h-Zp

## 1. Ringkasan
Proyek ini membandingkan dua cara ADC pada sinyal EKG, lalu tiga cara DAC (rekonstruksi):

| Tahap | Pilihan yang dibandingkan |
|---|---|
| ADC | **Level-Crossing (LC)**: sampel diambil hanya saat sinyal melewati level tegangan (lebar level = `delta`). **Uniform**: sampel diambil dengan jarak waktu tetap, dengan **total bit disamakan** dengan LC |
| DAC | **ZOH** (tahan nilai), **Linear** (garis lurus, setara FOH), **PCHIP** (kurva halus) |

Hasilnya dinilai dari jumlah titik (`N`), rasio kompresi berbasis bit (`CR_bits`, LC memperhitungkan timestamp), serta galat rekonstruksi (RMSE, PRD1, SNR) terhadap sinyal asli 360 Hz.

## 2. Rumusan masalah
1. Seberapa efisien kompresi data LC dibanding Uniform pada total bit yang sama?
2. Seberapa baik kualitas rekonstruksi (PRD1, RMSE, SNR) tiap skema ADC?
3. Metode rekonstruksi mana (ZOH, Linear, PCHIP) yang menghasilkan galat terkecil?

Jawaban dan pembahasan lengkap ada di laporan.

## 3. Isi repositori
```
.
├── ekg_adc_dac.py            # program utama (satu file)
├── requirements.txt
├── README.md
├── dataset/                  # 6 rekaman MIT-BIH (.hea, .dat, .atr)
├── results/
│   ├── results.csv           # semua hasil, satu baris per rekaman x delta x skema x metode (288 baris)
│   └── ringkasan.txt         # Tabel A (ADC) dan Tabel B (DAC) beserta catatan
└── figures/
    ├── 1_tradeoff.png             # 4 panel: PRD1, RMSE, SNR, waktu rekonstruksi terhadap CR
    └── 2_metode_rekonstruksi.png  # sinyal asli, sampel, dan hasil ZOH, Linear, PCHIP
```

## 4. Dataset
Sumber: **MIT-BIH Arrhythmia Database** (PhysioNet), https://physionet.org/content/mitdb

| Hal | Isi |
|---|---|
| Rekaman yang dipakai | 100, 101, 116, 118, 119, 200 |
| Berkas per rekaman | `.hea` (header), `.dat` (sinyal), `.atr` (anotasi) |
| Frekuensi sampling | 360 Hz |
| Resolusi | 11 bit |
| Kanal yang dipakai | MLII |
| Potongan yang dipakai | 60 detik pertama tiap rekaman (21.600 sampel) |

Catatan:
- Hanya 6 dari 48 rekaman yang dipakai, jadi hasil tidak boleh digeneralisasi ke semua pasien.
- Berkas `.atr` disertakan sebagai bagian dataset resmi, tetapi **tidak dipakai** oleh program ini (tidak ada deteksi detak).
- Dataset dilisensikan **Open Data Commons Attribution License v1.0** dan disertakan di repositori dengan atribusi kepada pembuatnya (lihat Referensi).

## 5. Instalasi
Dibutuhkan Python 3. Dari folder repositori:

```
python -m pip install -r requirements.txt
```

Library: `numpy`, `pandas`, `scipy`, `matplotlib`, `wfdb` (`wfdb` hanya dipakai untuk membaca data).

## 6. Cara menjalankan
Dari folder repositori (yang berisi folder `dataset`):

```
python ekg_adc_dac.py
```

Program memproses keenam rekaman (sekitar 6 detik pada lingkungan pengujian), mencetak ringkasan di terminal, lalu menyimpan `results/` dan `figures/`. Hasil lama akan **tertimpa**, jadi salin dulu bila ingin disimpan.

Pengaturan ada di bagian **PENGATURAN** pada awal file (tidak ada opsi terminal):

| Pengaturan | Fungsi | Nilai sekarang |
|---|---|---|
| `RECORDS` | Rekaman yang diproses | 100, 101, 116, 118, 119, 200 |
| `DELTAS` | Lebar level LC (mV) | 0.02, 0.04, 0.08, 0.15, 0.30, 0.50, 0.80, 1.20 |
| `DURASI` | Detik pertama yang dipakai | 60 |
| `AMP_BITS` | Bit per sampel amplitudo | 11 |
| `TS_BITS` | Asumsi bit timestamp tiap titik LC | 12 |
| `METODE` | Metode rekonstruksi | zoh, linear, pchip |
| `REKAMAN_CONTOH`, `MULAI_CONTOH`, `DURASI_CONTOH` | Potongan sinyal untuk gambar 2 | 100, detik ke-10, 2,5 detik |

## 7. Cara kerja singkat
| Bagian di kode | Fungsi |
|---|---|
| `baca_data` | Membaca 60 detik pertama sinyal kanal MLII |
| `adc_level_crossing` | ADC LC: level di kelipatan `delta`, titik dicatat saat sinyal melewati level, waktu lintas diperkirakan dengan interpolasi linear |
| `adc_uniform` | ADC uniform: mengambil tiap M sampel sampai jumlahnya mendekati target |
| `rekonstruksi` | DAC: ZOH, Linear, PCHIP |
| `ukur_galat` | RMSE (mV), PRD1 (%, rata-rata sinyal dibuang), SNR (dB) |
| `rekonstruksi_berwaktu` | Rekonstruksi sekaligus mengukur waktunya |
| `jalankan_percobaan` | Menjalankan semua kombinasi |
| `gambar_tradeoff`, `gambar_metode` | Membuat dua gambar |
| `buat_ringkasan` | Menyusun Tabel A, Tabel B, dan catatan |

Cara menghitung bit: LC = `jumlah titik x (AMP_BITS + TS_BITS)`, Uniform = `jumlah titik x AMP_BITS`. Jumlah titik Uniform diatur agar total bitnya mendekati LC (dengan pembulatan ke interval M bilangan bulat).

## 8. Keluaran
`results/results.csv` berisi kolom:

| Kolom | Arti |
|---|---|
| `record`, `delta_mV`, `scheme`, `method` | Identitas percobaan |
| `N` | Jumlah titik yang disimpan |
| `CR_bits` | Rasio kompresi berbasis bit (makin besar makin hemat) |
| `RMSE_mV`, `PRD1` | Galat rekonstruksi (makin kecil makin baik) |
| `SNR_dB` | Rasio sinyal terhadap galat (makin besar makin baik). Kosong bila galat praktis nol |
| `waktu_rek_ms` | Lama rekonstruksi (milidetik). **Bergantung pada komputer** |

Cara membaca: `CR_bits` di bawah 1 berarti skema memakai bit lebih banyak dari data asli. `PRD1` di atas 100 persen berarti rekonstruksi sudah lebih buruk daripada garis datar.

`results/ringkasan.txt` memuat **Tabel A** (N, CR_bits, PRD1 per delta untuk LC dan Uniform, rekonstruksi PCHIP) dan **Tabel B** (PRD1 per metode rekonstruksi pada delta tengah).

## 9. Reproduksibilitas
- Program dijalankan ulang dari berkas di repositori ini dengan Python 3.12.3, numpy 2.5.4, pandas 3.0.6, scipy 1.18.1, matplotlib 3.11.2, dan wfdb 5.12.0. Kolom `N`, `CR_bits`, `RMSE_mV`, `PRD1`, dan `SNR_dB` di `results.csv` **sama persis** dengan berkas di folder `results/`, begitu pula isi tabel di `ringkasan.txt`.
- Kolom `waktu_rek_ms` bisa berbeda pada tiap komputer dan tiap pengulangan.
- Tidak ada bilangan acak dalam program.

## 10. Asumsi dan keterbatasan
- Ini **simulasi digital** pada data yang sudah terdigitalisasi (360 Hz, 11 bit), bukan rangkaian ADC analog. Waktu lintas level LC adalah estimasi dari interpolasi linear.
- Jumlah bit timestamp (`TS_BITS = 12`) adalah **asumsi**. Nilainya memengaruhi `CR_bits` LC.
- Hanya 6 rekaman dan 60 detik pertama tiap rekaman. Hasil di gambar adalah rata-rata 6 rekaman, yang bisa menyembunyikan perbedaan antar rekaman.
- Uniform sampling tidak memakai filter anti-aliasing (sampel diambil langsung).
- Level LC berada di kelipatan absolut `delta`, jadi jumlah titik dapat dipengaruhi posisi garis dasar sinyal terhadap level.
- Rentang `delta` terbatas pada 8 nilai, dan gambar 2 memakai satu nilai delta tengah pada satu rekaman.
- Waktu rekonstruksi hanya indikasi kasar.
- Program tidak menguji deteksi detak jantung, sehingga tidak ada klaim tentang kelayakan klinis.

## 11. Referensi
- Moody, G. B., & Mark, R. G. (2001). The impact of the MIT-BIH Arrhythmia Database. *IEEE Engineering in Medicine and Biology Magazine*, 20(3), 45-50. https://doi.org/10.1109/51.932724
- Moody, G., & Mark, R. (2005). *MIT-BIH Arrhythmia Database* (version 1.0.0). PhysioNet. https://doi.org/10.13026/C2F305
- Pollard, T. J., dkk. (2026). PhysioNet as a global platform for biomedical research. *Nature Health*, 1(8), 792-795. https://doi.org/10.1038/s44360-026-00096-z

Sitasi dataset mengikuti halaman resmi PhysioNet saat repositori ini disusun. Periksa kembali halaman tersebut bila ada pembaruan. Daftar pustaka ilmiah lain ada di laporan akhir.

## 12. Lisensi dan atribusi
- Dataset: Open Data Commons Attribution License v1.0, hak cipta dataset ada pada pembuatnya.
- Kode: tidak menggunakan lisensi terbuka. Seluruh hak cipta dipegang oleh penulis.