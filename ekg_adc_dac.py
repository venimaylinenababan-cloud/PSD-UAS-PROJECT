import os
import time
import numpy as np
import pandas as pd
import wfdb
from scipy.interpolate import PchipInterpolator
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# =========================== PENGATURAN (boleh diubah) ===========================
RECORDS = ["100", "101", "116", "118", "119", "200"]       # rekaman di folder dataset
DELTAS = [0.02, 0.04, 0.08, 0.15, 0.30, 0.50, 0.80, 1.20]  # lebar anak tangga LC (mV)
DURASI = 60        # detik pertama yang dipakai dari tiap rekaman
AMP_BITS = 11      # bit per sampel amplitudo (resolusi MIT-BIH)
TS_BITS = 12       # ASUMSI: bit untuk menyimpan waktu (timestamp) tiap titik LC
METODE = ("zoh", "linear", "pchip")             # tiga cara DAC
SKEMA = ("LC", "Uniform (bit sama)")            # dua cara ADC
NAMA_METODE = {"zoh": "ZOH", "linear": "Linear (FOH)", "pchip": "PCHIP"}

# Pengaturan gambar 2 (contoh sinyal): potongan sinyal yang diperlihatkan
REKAMAN_CONTOH, MULAI_CONTOH, DURASI_CONTOH = "100", 10, 2.5   # mulai detik ke-10, selama 2,5 detik

FOLDER = os.path.dirname(os.path.abspath(__file__))
FOLDER_DATA = os.path.join(FOLDER, "dataset")
FOLDER_HASIL = os.path.join(FOLDER, "results")
FOLDER_GAMBAR = os.path.join(FOLDER, "figures")


# ====================== LANGKAH 1: BACA EKG ASLI ======================
def baca_data(rekaman):
    """Return: t (waktu, detik) dan x (tegangan, mV) dari DURASI detik pertama."""
    path = os.path.join(FOLDER_DATA, rekaman)
    kepala = wfdb.rdheader(path)
    kanal = kepala.sig_name.index("MLII")                  # pakai kanal MLII
    n = min(kepala.sig_len, int(DURASI * kepala.fs))       # jumlah sampel yang diambil
    x = wfdb.rdrecord(path, sampfrom=0, sampto=n, channels=[kanal]).p_signal[:, 0]
    t = np.arange(n) / kepala.fs
    return t, x


# ============================ LANGKAH 2: ADC ============================
def adc_level_crossing(t, x, delta):
    """
    Bayangkan anak tangga setinggi `delta` mV (0, delta, 2*delta, ...).
    Satu titik dicatat setiap kali sinyal MELEWATI satu anak tangga.
    Kalau sinyal datar (tidak pindah anak tangga), tidak ada titik yang dicatat.
    Return: waktu titik, nilai titik (jarak waktunya tidak sama).
    """
    waktu = [t[0]]                        # titik pertama selalu disimpan
    nilai = [x[0]]
    tangga = int(np.floor(x[0] / delta))  # sinyal sedang berada di anak tangga nomor berapa
    for i in range(1, len(x)):
        tangga_baru = int(np.floor(x[i] / delta))
        if tangga_baru == tangga:
            continue                      # masih di anak tangga yang sama, tidak ada titik
        # sinyal pindah anak tangga: cari tangga mana saja yang dilewati
        if tangga_baru > tangga:
            dilewati = range(tangga + 1, tangga_baru + 1)   # naik
        else:
            dilewati = range(tangga, tangga_baru, -1)       # turun
        for tg in dilewati:
            tinggi = tg * delta                             # tinggi anak tangga yang dilewati
            pecahan = (tinggi - x[i - 1]) / (x[i] - x[i - 1])   # kira-kira kapan melewatinya
            waktu.append(t[i - 1] + pecahan * (t[i] - t[i - 1]))
            nilai.append(tinggi)
        tangga = tangga_baru
    waktu.append(t[-1])                   # titik terakhir selalu disimpan
    nilai.append(x[-1])
    waktu, urut = np.unique(np.array(waktu), return_index=True)  # waktu harus naik, tanpa kembar
    return waktu, np.array(nilai)[urut]


def adc_uniform(t, x, jumlah_titik):
    """Ambil satu titik setiap M sampel, sampai jumlahnya kira-kira `jumlah_titik`."""
    M = max(1, int(round(len(x) / jumlah_titik)))     # ambil tiap M sampel
    indeks = np.arange(0, len(x), M)
    if indeks[-1] != len(x) - 1:
        indeks = np.append(indeks, len(x) - 1)        # titik terakhir selalu disimpan
    return t[indeks], x[indeks]


# ============================ LANGKAH 3: DAC ============================
def rekonstruksi(t_titik, x_titik, t_penuh, metode):
    """Sambung titik-titik menjadi sinyal penuh (dengan waktu t_penuh)."""
    if metode == "zoh":      # tahan nilai terakhir (seperti tangga)
        i = np.searchsorted(t_titik, t_penuh, side="right") - 1
        return x_titik[np.clip(i, 0, len(t_titik) - 1)]
    if metode == "linear":   # sambung dengan garis lurus
        return np.interp(t_penuh, t_titik, x_titik)
    if metode == "pchip":    # sambung dengan kurva halus
        return PchipInterpolator(t_titik, x_titik)(t_penuh)


# ===================== LANGKAH 4: UKUR GALAT REKONSTRUKSI =====================
def ukur_galat(x, xr):
    """Seberapa beda sinyal rekonstruksi (xr) dengan sinyal asli (x)."""
    selisih = x - xr
    rmse = np.sqrt(np.mean(selisih ** 2))                                           # mV, makin kecil makin baik
    prd1 = np.sqrt(np.sum(selisih ** 2) / np.sum((x - x.mean()) ** 2)) * 100        # persen, makin kecil makin baik
    # SNR (dB), makin besar makin baik. Kalau galat praktis nol, SNR tidak bermakna (NaN)
    snr = np.nan if prd1 < 1e-6 else 10 * np.log10(np.sum((x - x.mean()) ** 2) / np.sum(selisih ** 2))
    return rmse, prd1, snr


def rekonstruksi_berwaktu(t_titik, x_titik, t_penuh, metode):
    """Rekonstruksi + ukur lama proses (ms). Diulang 3 kali, diambil yang tercepat agar tidak terlalu acak."""
    tercepat = np.inf
    for _ in range(3):
        mulai = time.perf_counter()
        xr = rekonstruksi(t_titik, x_titik, t_penuh, metode)
        tercepat = min(tercepat, time.perf_counter() - mulai)
    return xr, tercepat * 1000


# ======================= LANGKAH 5: PERCOBAAN LENGKAP =======================
def jalankan_percobaan():
    baris = []
    for rekaman in RECORDS:
        try:
            t, x = baca_data(rekaman)
        except Exception as e:
            print("LEWATI rekaman", rekaman, "->", type(e).__name__, e)
            continue
        bit_asli = len(x) * AMP_BITS
        for delta in DELTAS:
            # ADC cara 1: Level-Crossing. Tiap titik = amplitudo + timestamp
            t_lc, x_lc = adc_level_crossing(t, x, delta)
            bit_lc = len(t_lc) * (AMP_BITS + TS_BITS)
            # ADC cara 2: Uniform dengan TOTAL BIT yang sama dengan LC (perbandingan adil)
            t_un, x_un = adc_uniform(t, x, max(2, round(bit_lc / AMP_BITS)))
            bit_un = len(t_un) * AMP_BITS
            for skema, tt, xx, bit in (("LC", t_lc, x_lc, bit_lc),
                                       ("Uniform (bit sama)", t_un, x_un, bit_un)):
                for metode in METODE:
                    xr, ms = rekonstruksi_berwaktu(tt, xx, t, metode)
                    rmse, prd1, snr = ukur_galat(x, xr)
                    baris.append(dict(record=rekaman, delta_mV=delta, scheme=skema, method=metode,
                                      N=len(tt), CR_bits=bit_asli / bit, RMSE_mV=rmse, PRD1=prd1,
                                      SNR_dB=snr, waktu_rek_ms=ms))
        print("selesai rekaman", rekaman)
    return pd.DataFrame(baris)


# ================================== GAMBAR ==================================
def gambar_tradeoff(df):
    """
    Gambar 1: empat panel (a) PRD, (b) RMSE, (c) SNR, (d) waktu rekonstruksi, semuanya terhadap CR.
    Warna = cara ADC (merah LC, biru Uniform). Bentuk garis = cara DAC (ZOH, Linear, PCHIP).
    Tiap titik = satu nilai delta (rata-rata 6 rekaman).
    """
    warna = {"LC": "crimson", "Uniform (bit sama)": "tab:blue"}
    gaya = {"zoh": (":", "s"), "linear": ("--", "^"), "pchip": ("-", "o")}
    panel = [("PRD1", "PRD1 (%)", "(a)"), ("RMSE_mV", "RMSE (mV)", "(b)"),
             ("SNR_dB", "SNR (dB)", "(c)"), ("waktu_rek_ms", "Waktu rekonstruksi (ms)", "(d)")]
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))
    for ax, (kolom, label, huruf) in zip(axes.ravel(), panel):
        for skema in SKEMA:
            for metode in METODE:
                d = df[(df.scheme == skema) & (df.method == metode)]
                rata = d.groupby("delta_mV")[["CR_bits", kolom]].agg(lambda s: np.mean(s.to_numpy()))
                ls, mk = gaya[metode]
                ax.plot(rata.CR_bits, rata[kolom], color=warna[skema], ls=ls, marker=mk, ms=4, lw=1.4,
                        label=f"{skema} + {NAMA_METODE[metode]}")
        ax.set_title(f"{huruf} {label} terhadap Compression Ratio", loc="left", fontsize=10)
        ax.set_xlabel("Compression Ratio berbasis bit (makin ke kanan makin hemat)", fontsize=9)
        ax.set_ylabel(label, fontsize=9)
        ax.grid(alpha=0.3)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.03), ncol=3, fontsize=9)
    fig.suptitle("Perbandingan ADC (LC vs Uniform) dan DAC (ZOH, Linear, PCHIP), rata-rata 6 rekaman", fontsize=12)
    fig.text(0.5, 0.005, "Titik SNR yang tidak digambar = galat praktis nol (SNR tidak bermakna). "
             "Waktu rekonstruksi bergantung pada komputer.", ha="center", fontsize=8, color="gray")
    plt.tight_layout(rect=[0, 0.11, 1, 0.96])
    plt.savefig(os.path.join(FOLDER_GAMBAR, "1_tradeoff.png"), dpi=130)
    plt.close(fig)


def gambar_metode():
    """
    Gambar 2: potongan sinyal EKG. Garis putus-putus hitam = sinyal asli, titik merah = sampel dari ADC,
    lalu hasil sambungan DAC: ZOH (tangga), Linear/FOH (garis lurus), PCHIP (kurva halus).
    """
    delta = sorted(DELTAS)[len(DELTAS) // 2]                      # delta tengah
    t, x = baca_data(REKAMAN_CONTOH)
    t_lc, x_lc = adc_level_crossing(t, x, delta)
    bit_lc = len(t_lc) * (AMP_BITS + TS_BITS)
    t_un, x_un = adc_uniform(t, x, max(2, round(bit_lc / AMP_BITS)))   # total bit sama
    jendela = (t >= MULAI_CONTOH) & (t < MULAI_CONTOH + DURASI_CONTOH)
    warna = {"zoh": "tab:blue", "linear": "limegreen", "pchip": "darkorange"}

    fig, axes = plt.subplots(2, 1, figsize=(11, 8.5), sharex=True)
    for ax, (judul, tt, xx) in zip(axes, (("ADC Level-Crossing", t_lc, x_lc), ("ADC Uniform (total bit sama)", t_un, x_un))):
        ax.plot(t[jendela], x[jendela], "k--", lw=1.3, label="Sinyal asli")
        for metode in METODE:
            xr = rekonstruksi(tt, xx, t, metode)
            prd1 = ukur_galat(x, xr)[1]
            ax.plot(t[jendela], xr[jendela], color=warna[metode], lw=1.8 if metode != "pchip" else 1.3,
                    label=f"{NAMA_METODE[metode]} (PRD1 {prd1:.1f}%)")
        dalam = (tt >= MULAI_CONTOH) & (tt < MULAI_CONTOH + DURASI_CONTOH)
        ax.vlines(tt[dalam], 0, xx[dalam], colors="red", lw=0.6, alpha=0.5)       # batang sampel
        ax.plot(tt[dalam], xx[dalam], "ro", ms=4, label=f"Sampel ({dalam.sum()} titik di potongan ini)")
        ax.set_title(f"{judul}, delta = {delta} mV", loc="left", fontsize=10)
        ax.set_ylabel("Amplitudo (mV)")
        ax.set_xlim(MULAI_CONTOH, MULAI_CONTOH + DURASI_CONTOH)
        ax.grid(alpha=0.3)
        ax.legend(loc="upper right", fontsize=8)
    axes[1].set_xlabel("Waktu (detik)")
    fig.suptitle(f"Perbandingan metode rekonstruksi (DAC), rekaman {REKAMAN_CONTOH}. "
                 "PRD1 dihitung dari seluruh 60 detik rekaman", fontsize=11)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(os.path.join(FOLDER_GAMBAR, "2_metode_rekonstruksi.png"), dpi=130)
    plt.close(fig)


# ================================ RINGKASAN ================================
def buat_ringkasan(df):
    p = df[df.method == "pchip"]
    delta_tengah = sorted(DELTAS)[len(DELTAS) // 2]
    L = ["TABEL A. ADC: LC vs Uniform (total bit sama), rekonstruksi PCHIP, rata-rata 6 rekaman",
         "N = jumlah titik, CR_bits = hemat bit (makin besar makin hemat), PRD1 = galat % (makin kecil makin baik)",
         p.groupby(["delta_mV", "scheme"])[["N", "CR_bits", "PRD1"]].mean().round(2)
          .unstack("scheme").to_string(), "",
         f"TABEL B. DAC: PRD1 (%) per metode rekonstruksi pada delta = {delta_tengah} mV",
         df[df.delta_mV == delta_tengah].pivot_table(index="method", columns="scheme", values="PRD1")
          .reindex(list(METODE))[list(SKEMA)].round(1).to_string(), ""]
    lc = p[p.scheme == "LC"]
    un = p[p.scheme == "Uniform (bit sama)"]
    gab = lc.merge(un, on=["record", "delta_mV"], suffixes=("_lc", "_un"))
    hemat = gab[gab.CR_bits_lc >= 1]      # hanya kasus ketika LC benar-benar menghemat bit
    L.append(f"Catatan 1: LC lebih boros dari data asli (CR_bits < 1) pada {(lc.CR_bits < 1).sum()} dari {len(lc)} kombinasi rekaman x delta.")
    L.append(f"Catatan 2: pada total bit sama, PRD1 LC lebih kecil dari Uniform di {(hemat.PRD1_lc < hemat.PRD1_un).sum()} dari {len(hemat)} kasus "
             "(hanya kasus ketika LC benar-benar menghemat bit).")
    return "\n".join(L)


# ================================== PROGRAM ==================================
if __name__ == "__main__":
    os.makedirs(FOLDER_HASIL, exist_ok=True)
    os.makedirs(FOLDER_GAMBAR, exist_ok=True)

    df = jalankan_percobaan()
    df.to_csv(os.path.join(FOLDER_HASIL, "results.csv"), index=False)       # keluaran 1
    ringkasan = buat_ringkasan(df)
    with open(os.path.join(FOLDER_HASIL, "ringkasan.txt"), "w", encoding="utf-8") as f:
        f.write(ringkasan)
    gambar_tradeoff(df)                                                      # keluaran 2
    gambar_metode()                                                          # keluaran 3
    print("\n" + ringkasan)
    print("\nTersimpan di folder results/ dan figures/")