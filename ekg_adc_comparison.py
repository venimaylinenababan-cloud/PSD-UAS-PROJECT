import os
import csv
import argparse
import numpy as np
import scipy.signal as sg
import scipy.interpolate as ip
import wfdb
import wfdb.processing as wp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- pengaturan
RECORDS = ["100", "101", "116", "118", "119", "200"]        # isi folder dataset
DELTAS = [0.02, 0.04, 0.08, 0.15, 0.30, 0.50, 0.80, 1.20]  # lebar level LC (mV)
AMP_BITS = 11                                               # resolusi MIT-BIH
METHODS = ("zoh", "linear", "pchip")
SCHEMES = ("LC", "Uniform (sampel sama)", "Uniform (bit sama)")
BEAT_SYMBOLS = set("NLRBAaJSVrFejnE/fQ")                    # simbol anotasi yang berarti detak
TOL = 0.150                                                 # toleransi pencocokan puncak R (detik)
GUARD = 1.0                                                 # abaikan 1 detik di tepi sinyal


# ------------------------------------------------------------ 1. baca data
def load_record(rec, data_dir, dur, channel="MLII"):
    """Baca `dur` detik pertama. Return fs, t (detik), x (mV), beat_times (detik)."""
    path = os.path.join(data_dir, rec)
    head = wfdb.rdheader(path)
    ch = head.sig_name.index(channel)                  # ValueError bila kanal tidak ada
    fs = head.fs
    n = min(head.sig_len, int(round(dur * fs)))
    r = wfdb.rdrecord(path, sampfrom=0, sampto=n, channels=[ch])
    x = r.p_signal[:, 0].astype(float)                 # sudah dalam mV
    ann = wfdb.rdann(path, "atr", sampfrom=0, sampto=n)
    beat_idx = np.array([s for s, sym in zip(ann.sample, ann.symbol) if sym in BEAT_SYMBOLS])
    t = np.arange(len(x)) / fs
    return fs, t, x, beat_idx / fs


# --------------------------------------------------------------- 2. ADC
def level_crossing_adc(t, x, delta):
    """
    ADC Level-Crossing dengan level seragam: level ke-k berada di k * delta (mV).
    Sampel dicatat hanya saat sinyal MELEWATI sebuah level.
    Waktu lintas diperkirakan dengan interpolasi linear antara dua sampel 360 Hz
    (ini simulasi digital, bukan rangkaian ADC analog).
    Return: t_lc, x_lc (jarak waktu tidak seragam, tiap titik = (waktu, nilai level)).
    """
    times = [t[0]]                       # titik awal selalu disimpan
    values = [x[0]]
    k = int(np.floor(x[0] / delta))      # nomor level (anak tangga) saat ini
    for i in range(1, len(x)):
        k_new = int(np.floor(x[i] / delta))
        if k_new == k:
            continue                     # tidak melewati level baru, tidak ada sampel
        # sinyal naik atau turun melewati satu atau beberapa level
        if k_new > k:
            levels = range(k + 1, k_new + 1)       # naik: level k+1 sampai k_new
        else:
            levels = range(k, k_new, -1)           # turun: level k sampai k_new+1
        for lv in levels:
            level_value = lv * delta
            frac = (level_value - x[i - 1]) / (x[i] - x[i - 1])   # posisi lintas di antara 2 sampel
            times.append(t[i - 1] + frac * (t[i] - t[i - 1]))
            values.append(level_value)
        k = k_new
    times.append(t[-1])                  # titik akhir selalu disimpan
    values.append(x[-1])
    times, keep = np.unique(np.array(times), return_index=True)    # waktu harus naik tegas
    return times, np.array(values)[keep]


def uniform_adc(t, x, n_target, antialias=False):
    """
    ADC Uniform dengan jumlah sampel sekitar n_target.
    Dilakukan dengan mengambil tiap M sampel (M bilangan bulat), jadi fs efektif = 360 / M.
    antialias=True: sinyal difilter lowpass dulu (Butterworth) agar tidak terjadi aliasing.
    """
    M = max(1, int(round(len(x) / n_target)))
    xs = x
    if antialias and M > 1:
        sos = sg.butter(4, 0.9 / M, output="sos")     # cutoff 90% dari Nyquist yang baru
        xs = sg.sosfiltfilt(sos, x)
    idx = np.arange(0, len(x), M)
    if idx[-1] != len(x) - 1:
        idx = np.append(idx, len(x) - 1)
    return t[idx], xs[idx], M


# --------------------------------------------------------------- 3. DAC
def reconstruct(t_s, x_s, t_grid, method):
    """Sambung titik sampel menjadi sinyal di grid waktu seragam."""
    if method == "zoh":                                   # tahan nilai terakhir (seperti tangga)
        i = np.clip(np.searchsorted(t_s, t_grid, side="right") - 1, 0, len(t_s) - 1)
        return x_s[i]
    if method == "linear":                                # sambung dengan garis lurus
        return np.interp(t_grid, t_s, x_s)
    if method == "pchip":                                 # kurva halus tanpa overshoot
        return ip.PchipInterpolator(t_s, x_s)(t_grid)
    raise ValueError(method)


# ------------------------------------------------------------- 4. metrik
def metrics(x, xr):
    """RMSE (mV), PRD1 (%) dengan mean dibuang, SNR (dB)."""
    e = x - xr
    xc = x - x.mean()
    rmse = np.sqrt(np.mean(e ** 2))
    prd1 = np.sqrt(np.sum(e ** 2) / np.sum(xc ** 2)) * 100
    snr = 10 * np.log10(np.sum(xc ** 2) / max(np.sum(e ** 2), 1e-30))
    return rmse, prd1, snr


def qrs_scores(xr, fs, beat_times):
    """Deteksi puncak R dengan wfdb xqrs, lalu cocokkan dengan anotasi (toleransi 150 ms)."""
    try:
        det = wp.xqrs_detect(xr, fs, verbose=False)
    except Exception:
        det = np.array([], dtype=int)                    # detektor gagal pada sinyal rusak
    det = np.asarray(det, dtype=int)
    lo, hi = GUARD * fs, (len(xr) / fs - GUARD) * fs
    det = det[(det >= lo) & (det <= hi)]
    ref = np.round(beat_times * fs).astype(int)
    ref = ref[(ref >= lo) & (ref <= hi)]
    if len(det) == 0 or len(ref) == 0:
        return 0.0, 0.0, 0.0
    c = wp.compare_annotations(ref, det, int(round(TOL * fs)))
    se, ppv = 100 * c.sensitivity, 100 * c.positive_predictivity
    f1 = 2 * se * ppv / (se + ppv) if (se + ppv) > 0 else 0.0
    return se, ppv, f1


# ------------------------------------------------------------ 5. eksperimen
def run_one(rec, data_dir, dur, deltas, ts_bits, antialias):
    fs, t, x, beats = load_record(rec, data_dir, dur)
    n = len(x)
    bits_raw = n * AMP_BITS
    rows = []
    for d in deltas:
        tl, xl = level_crossing_adc(t, x, d)
        n_lc = len(tl)
        bits_lc = n_lc * (AMP_BITS + ts_bits)              # tiap event = amplitudo + timestamp
        tu1, xu1, M1 = uniform_adc(t, x, n_lc, antialias)                          # sampel sama
        tu2, xu2, M2 = uniform_adc(t, x, max(2, round(bits_lc / AMP_BITS)), antialias)  # bit sama
        schemes = {
            SCHEMES[0]: (tl, xl, bits_lc, None),
            SCHEMES[1]: (tu1, xu1, len(tu1) * AMP_BITS, M1),
            SCHEMES[2]: (tu2, xu2, len(tu2) * AMP_BITS, M2),
        }
        for name, (ts, xs, bits, M) in schemes.items():
            for m in METHODS:
                xr = reconstruct(ts, xs, t, m)
                rmse, prd1, snr = metrics(x, xr)
                se, ppv, f1 = qrs_scores(xr, fs, beats)
                rows.append(dict(
                    record=rec, delta_mV=d, scheme=name, method=m, N=len(ts),
                    fs_eff_Hz=(fs / M) if M else float("nan"),
                    CR_sample=n / len(ts), CR_bits=bits_raw / bits,
                    RMSE_mV=rmse, PRD1=prd1, SNR_dB=snr, Se=se, PPV=ppv, F1=f1))
    return rows


# --------------------------------------------------------------- 6. grafik
def mean_curve(rows, scheme, method, xkey, ykey, deltas):
    xs, ys = [], []
    for d in deltas:
        sel = [r for r in rows if r["scheme"] == scheme and r["method"] == method and r["delta_mV"] == d]
        xs.append(np.mean([r[xkey] for r in sel]))
        ys.append(np.mean([r[ykey] for r in sel]))
    return np.array(xs), np.array(ys)


def plot_tradeoff(rows, deltas, out, method="pchip"):
    colors = dict(zip(SCHEMES, ("crimson", "tab:blue", "tab:green")))
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for k, (ykey, ylab) in enumerate([("PRD1", "PRD1 (%)"), ("F1", "F1 deteksi puncak R (%)")]):
        for s in SCHEMES:
            xm, ym = mean_curve(rows, s, method, "CR_bits", ykey, deltas)
            ax[k].plot(xm, ym, "o-", color=colors[s], label=s)
        ax[k].set_xlabel("Compression Ratio berbasis bit (rata-rata antar rekaman)")
        ax[k].set_ylabel(ylab)
        ax[k].grid(alpha=0.3)
    ax[0].set_title(f"Kemiripan sinyal ({method.upper()}): makin rendah makin baik")
    ax[1].set_title("Deteksi puncak R: makin tinggi makin baik")
    ax[0].legend()
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close(fig)


def plot_methods(rows, deltas, out):
    d_mid = sorted(deltas)[len(deltas) // 2]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    w = 0.25
    for k, (ykey, ylab) in enumerate([("PRD1", "PRD1 (%)"), ("F1", "F1 (%)")]):
        for j, s in enumerate(SCHEMES):
            vals = [np.mean([r[ykey] for r in rows if r["scheme"] == s and r["method"] == m
                             and r["delta_mV"] == d_mid]) for m in METHODS]
            ax[k].bar(np.arange(3) + j * w, vals, w, label=s)
        ax[k].set_xticks(np.arange(3) + w)
        ax[k].set_xticklabels([m.upper() for m in METHODS])
        ax[k].set_ylabel(ylab)
        ax[k].grid(axis="y", alpha=0.3)
    ax[0].set_title(f"Metode rekonstruksi (delta = {d_mid} mV)")
    ax[0].legend()
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close(fig)


def plot_per_record(rows, records, deltas, out, method="pchip"):
    cmap = plt.get_cmap("tab10")
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for k, (ykey, ylab) in enumerate([("PRD1", "PRD1 (%)"), ("F1", "F1 deteksi puncak R (%)")]):
        for i, rec in enumerate(records):
            for s_name, ls, lab in ((SCHEMES[0], "-", "LC"), (SCHEMES[2], "--", "Uniform")):
                pts = sorted((r["CR_bits"], r[ykey]) for r in rows
                             if r["record"] == rec and r["scheme"] == s_name and r["method"] == method)
                ax[k].plot(*zip(*pts), ls, color=cmap(i), marker="o", ms=3, label=f"{rec} {lab}")
        ax[k].set_xlabel("Compression Ratio berbasis bit")
        ax[k].set_ylabel(ylab)
        ax[k].grid(alpha=0.3)
    ax[0].set_title("Per rekaman (tegas = LC, putus-putus = Uniform bit sama)")
    ax[1].legend(fontsize=7, ncol=2)
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    plt.close(fig)


# ------------------------------------------------------------------- main
def main(argv=None):
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--records", nargs="+", default=RECORDS)
    ap.add_argument("--deltas", nargs="+", type=float, default=DELTAS)
    ap.add_argument("--dur", type=float, default=60.0, help="durasi potongan tiap rekaman (detik)")
    ap.add_argument("--ts-bits", type=int, default=12, help="asumsi bit per timestamp LC")
    ap.add_argument("--antialias", action="store_true", help="uniform memakai filter anti-aliasing")
    ap.add_argument("--data-dir", default=os.path.join(here, "dataset"))
    ap.add_argument("--out", default=here)
    a = ap.parse_args(argv)

    rows, done = [], []
    for rec in a.records:
        try:
            rows += run_one(rec, a.data_dir, a.dur, a.deltas, a.ts_bits, a.antialias)
            done.append(rec)
            print("selesai rekaman", rec)
        except Exception as e:
            print("LEWATI rekaman", rec, "->", type(e).__name__, e)
    if not rows:
        raise SystemExit("Tidak ada rekaman yang berhasil dibaca. Cek folder dataset.")

    os.makedirs(os.path.join(a.out, "results"), exist_ok=True)
    os.makedirs(os.path.join(a.out, "figures"), exist_ok=True)
    with open(os.path.join(a.out, "results", "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    plot_tradeoff(rows, a.deltas, os.path.join(a.out, "figures", "tradeoff_prd_f1.png"))
    plot_methods(rows, a.deltas, os.path.join(a.out, "figures", "metode_rekonstruksi.png"))
    plot_per_record(rows, done, a.deltas, os.path.join(a.out, "figures", "per_rekaman.png"))

    print("\nRingkasan rata-rata antar rekaman (rekonstruksi PCHIP):")
    print(f"{'delta':>6} {'skema':<22}{'CR_bit':>8}{'PRD1 %':>9}{'F1 %':>8}")
    for d in a.deltas:
        for s in SCHEMES:
            sel = [r for r in rows if r["delta_mV"] == d and r["scheme"] == s and r["method"] == "pchip"]
            print(f"{d:>6} {s:<22}{np.mean([r['CR_bits'] for r in sel]):>8.2f}"
                  f"{np.mean([r['PRD1'] for r in sel]):>9.1f}{np.mean([r['F1'] for r in sel]):>8.1f}")
    print("\nRekaman diproses:", ", ".join(done))
    print("Tersimpan: results/results.csv dan figures/*.png")
    return rows


if __name__ == "__main__":
    main()