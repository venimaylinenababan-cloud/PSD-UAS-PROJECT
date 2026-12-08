# Perbandingan ADC Level-Crossing dan Uniform Sampling pada Sinyal EKG

Proyek UAS **Digital Signal Processing (DSP)**, Program Studi S1 Sains Data, FMIPA, Universitas Negeri Surabaya, Tahun Akademik 2026/2027.
Topik: **4. Digital-to-Analog Conversion (DAC) dan Analog-to-Digital Conversion (ADC)**, dengan studi kasus sinyal biomedis nyata (topik 8).

- Kelompok: `[isi nomor kelompok]`
- Anggota: `[isi nama anggota]`
- Video penjelasan: `[isi tautan YouTube]`

## 1. Ringkasan
Proyek ini membandingkan dua cara mengubah sinyal EKG menjadi data digital:

1. **Uniform sampling**, yaitu mengambil sampel dengan jarak waktu tetap.
2. **Level-crossing (LC) sampling** atau event-driven, yaitu mengambil sampel hanya ketika sinyal melewati level tegangan tertentu.

Titik sampel dari kedua cara disambung kembali (rekonstruksi atau DAC) dengan tiga metode, lalu hasilnya diukur dari tiga sisi: **seberapa hemat datanya**, **seberapa mirip dengan sinyal asli**, dan **apakah puncak R (detak jantung) masih terdeteksi**.

## 2. Rumusan masalah
1. Berapa penghematan data level-crossing dibanding sampling seragam, baik berdasarkan jumlah sampel maupun jumlah bit (termasuk timestamp)?
2. Seberapa mirip sinyal hasil rekonstruksi dengan sinyal asli (PRD, SNR, RMSE) pada tiap skema dan metode rekonstruksi?
3. Apakah puncak R masih terdeteksi dengan baik setelah rekonstruksi (sensitivitas, positive predictivity, F1)?
4. Pada kondisi apa level-crossing tidak lagi menguntungkan?

Jawaban dan pembahasan lengkap ada di laporan.

## 3. Struktur repositori
```
.
├── ekg_adc_comparison.py     # program utama (satu file)
├── requirements.txt          # daftar library
├── README.md
├── dataset/                  # 6 rekaman MIT-BIH (.hea, .dat, .atr)
├── results/
│   └── results.csv           # semua hasil percobaan (432 baris)
└── figures/
    ├── tradeoff_prd_f1.png       # PRD1 dan F1 terhadap compression ratio (rata-rata)
    ├── metode_rekonstruksi.png   # perbandingan ZOH, linear, PCHIP
    └── per_rekaman.png           # hasil tiap rekaman
```

## 4. Dataset
Sumber: **MIT-BIH Arrhythmia Database** (PhysioNet), https://physionet.org/content/mitdb

| Hal | Isi |
|---|---|
| Rekaman yang dipakai | 100, 101, 116, 118, 119, 200 |
| Berkas per rekaman | `.hea` (header), `.dat` (sinyal), `.atr` (anotasi detak oleh ahli) |
| Frekuensi sampling | 360 Hz |
| Resolusi | 11 bit |
| Panjang rekaman | 650.000 sampel (sekitar 30 menit) |
| Kanal yang dipakai | MLII (kanal pertama) |
| Potongan yang dipakai | 60 detik pertama tiap rekaman |

Catatan penggunaan:
- Hanya 6 dari 48 rekaman yang dipakai. Hasil tidak boleh digeneralisasi ke semua pasien atau dianggap mewakili prevalensi aritmia.
- Anotasi ahli dipakai sebagai acuan untuk menilai deteksi puncak R.
- Dataset dilisensikan **Open Data Commons Attribution License v1.0**. Berkas disertakan di repositori dengan atribusi kepada pembuatnya (lihat bagian Referensi).

## 5. Instalasi
Dibutuhkan Python 3. Dari folder repositori:

```
python -m pip install -r requirements.txt
```

Library yang dipakai: `numpy`, `scipy`, `matplotlib`, `wfdb`.

## 6. Cara menjalankan
Dari folder repositori (yang berisi folder `dataset`):

```
python ekg_adc_comparison.py
```

Program memproses keenam rekaman, lalu menyimpan `results/results.csv` dan tiga gambar di `figures/`. Ringkasan rata-rata juga dicetak di terminal.

Opsi tambahan:

| Opsi | Fungsi | Bawaan |
|---|---|---|
| `--records 100 119` | Memilih rekaman tertentu | semua 6 rekaman |
| `--deltas 0.1 0.3` | Memilih lebar level LC (mV) | 0.02 sampai 1.2 (8 nilai) |
| `--dur 60` | Durasi potongan tiap rekaman (detik) | 60 |
| `--ts-bits 12` | Asumsi jumlah bit untuk timestamp tiap titik LC | 12 |
| `--antialias` | Uniform sampling difilter lowpass dulu | mati |
| `--data-dir PATH` | Lokasi folder dataset | `./dataset` |
| `--out PATH` | Lokasi folder keluaran | folder skrip |

Contoh analisis sensitivitas timestamp (simpan hasil tiap run ke folder berbeda):

```
python ekg_adc_comparison.py --ts-bits 8 --out hasil_ts8
python ekg_adc_comparison.py --ts-bits 16 --out hasil_ts16
python ekg_adc_comparison.py --antialias --out hasil_aa
```

## 7. Cara kerja singkat
| Bagian di kode | Fungsi |
|---|---|
| `load_record` | Membaca sinyal dan anotasi dengan `wfdb` |
| `level_crossing_adc` | ADC level-crossing: level di kelipatan `delta`, sampel dicatat saat sinyal melewati level, waktu lintas diperkirakan dengan interpolasi linear |
| `uniform_adc` | ADC uniform: mengambil tiap M sampel, dengan opsi filter anti-aliasing |
| `reconstruct` | DAC: ZOH (tahan nilai), linear, dan PCHIP |
| `metrics` | RMSE, PRD1 (rata-rata sinyal dibuang), SNR |
| `qrs_scores` | Deteksi puncak R dengan `wfdb.processing.xqrs_detect`, dicocokkan dengan anotasi (toleransi 150 ms), lalu dihitung Se, PPV, F1 |
| `run_one` | Menjalankan semua kombinasi untuk satu rekaman |

Tiga skema dibandingkan pada setiap nilai `delta`:
- **LC**
- **Uniform (sampel sama)**: jumlah titik disamakan dengan LC
- **Uniform (bit sama)**: total bit disamakan dengan LC, termasuk biaya timestamp

Biaya bit LC dihitung `jumlah titik x (11 + ts_bits)`, sedangkan uniform `jumlah titik x 11`.

## 8. Keluaran
`results/results.csv` berisi satu baris untuk setiap kombinasi rekaman, delta, skema, dan metode.

| Kolom | Arti |
|---|---|
| `record`, `delta_mV`, `scheme`, `method` | Identitas percobaan |
| `N` | Jumlah titik yang disimpan |
| `fs_eff_Hz` | Frekuensi sampling efektif (kosong untuk LC) |
| `CR_sample` | Rasio kompresi berdasarkan jumlah sampel |
| `CR_bits` | Rasio kompresi berdasarkan jumlah bit |
| `RMSE_mV`, `PRD1`, `SNR_dB` | Kemiripan sinyal rekonstruksi dengan sinyal asli |
| `Se`, `PPV`, `F1` | Kualitas deteksi puncak R (persen) |

Cara membaca: `CR_bits` di bawah 1 berarti skema memakai bit lebih banyak dari data asli. `PRD1` di atas 100 persen berarti rekonstruksi sudah lebih buruk daripada garis datar. `SNR_dB` yang sangat besar pada kondisi tanpa error tidak bermakna, jadi gunakan `PRD1` untuk perbandingan.

## 9. Reproduksibilitas
- Program dijalankan ulang dari berkas yang ada di repositori ini pada lingkungan: Python 3.12.3, numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2, wfdb 5.12.0. Waktu proses sekitar 5 detik.
- Hasil `results.csv` dari lingkungan tersebut **sama persis** (selisih maksimum 0 pada semua kolom numerik) dengan hasil yang dijalankan di komputer anggota kelompok.
- Tidak ada bilangan acak di dalam program, jadi hasilnya deterministik untuk data dan parameter yang sama.
- Hasil di komputer lain bisa sedikit berbeda bila versi `wfdb` berbeda, karena deteksi puncak R bergantung pada implementasi library.

## 10. Asumsi dan keterbatasan
- Ini **simulasi digital** pada data yang sudah terdigitalisasi (360 Hz, 11 bit), bukan rangkaian ADC analog sungguhan. Waktu lintas level LC adalah estimasi dari interpolasi linear.
- Jumlah bit timestamp (`--ts-bits`, bawaan 12) adalah **asumsi**. Nilainya memengaruhi `CR_bits`, jadi perlu dilihat sensitivitasnya.
- Hanya 6 rekaman dan 60 detik pertama tiap rekaman.
- Deteksi puncak R memakai satu detektor standar (`xqrs_detect`). Detektor lain bisa memberi nilai F1 berbeda.
- Level LC berada di kelipatan `delta`, sehingga jumlah titik bisa bergantung pada posisi sinyal terhadap level.
- Pilihan nilai `delta` terbatas pada 8 titik, jadi batas "aman" hanya terbaca secara kasar.
- Uniform sampling secara bawaan tidak memakai filter anti-aliasing. Gunakan `--antialias` untuk versi berfilter.

## 11. Catatan saat menjalankan
Saat program berjalan, `wfdb` dapat mencetak `RuntimeWarning: divide by zero` dari detektornya. Pesan ini muncul pada pemrosesan sinyal rekonstruksi tertentu dan tidak menghentikan program. Bila detektor gagal pada suatu sinyal, program mencatat skor 0 untuk kombinasi itu.

## 12. Referensi
Dataset:
- Moody, G. B., & Mark, R. G. (2001). The impact of the MIT-BIH Arrhythmia Database. *IEEE Engineering in Medicine and Biology Magazine*, 20(3), 45-50. https://doi.org/10.1109/51.932724
- Moody, G., & Mark, R. (2005). *MIT-BIH Arrhythmia Database* (version 1.0.0). PhysioNet. https://doi.org/10.13026/C2F305
- Pollard, T. J., dkk. (2026). PhysioNet as a global platform for biomedical research. *Nature Health*, 1(8), 792-795. https://doi.org/10.1038/s44360-026-00096-z

Rujukan sitasi di atas mengikuti halaman resmi dataset pada saat repositori ini disusun. Periksa kembali halaman PhysioNet bila ada pembaruan.

Daftar pustaka ilmiah yang menjadi landasan proyek ada di laporan akhir.

## 13. Lisensi dan atribusi
- Dataset: Open Data Commons Attribution License v1.0, hak cipta dataset ada pada pembuatnya (lihat referensi).
- Kode: `[isi lisensi yang dipilih kelompok]`
