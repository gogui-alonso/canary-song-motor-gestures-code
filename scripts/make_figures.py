#!/usr/bin/env python3
"""Figures from the simulation outputs (run `make run` first).

For each gesture type (P0, P1, P2, pulsatile) draws three aligned panels:
  A  mean activity of selected neural populations (stage 1, 'neuronas-*.dat')
  B  the two motor gestures sent to the syrinx: pressure (beta) and tension (nXII-driven)
  C  spectrogram of the synthetic sound (stage 2)

Usage: make_figures.py <output_dir> <figures_dir>
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import mlab

out, figdir = sys.argv[1], sys.argv[2]
os.makedirs(figdir, exist_ok=True)

DT_NEURAL = 1 / 20000.0          # integration step in integral_*.c
FS_SOUND = 882000.0 / 45.0       # fona_*.c writes one sample every 45 steps of dt = 1/882000 s

# type -> (label, neuron file, gesture file, sound file)
TYPES = {
    "p0":        ("P0 (bilateral)",     "neuronas-p0.dat",           "presion-tension-dtb2-dtb-vtb.p0.dat",           "p0-bilateral.dat"),
    "p1":        ("P1 (down)",          "neuronas-p1_down.dat",      "presion-tension-dtb2-dtb-vtb.p1-down.dat",      "p1-down2.dat"),
    "p2":        ("P2 (bilateral)",     "neuronas-p2-new.dat",       "presion-tension-dtb2-dtb-vtb.p2.dat",           "p2-bilateral0.dat"),
    "pulsatile": ("Pulsatile (up)",     "neuronas-pulsatil_up.dat",  "presion-tension-dtb2-dtb-vtb.pulsatil-up.dat",  "pulsatil-up.dat"),
}
# colour-vision-safe (Okabe-Ito) hues, fixed order
C = ["#0072B2", "#D55E00", "#009E73"]
INK, GRID = "#222222", "#DDDDDD"

plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": .5, "legend.frameon": False})

for key, (label, fn, fg, fs) in TYPES.items():
    neu = np.loadtxt(os.path.join(out, fn), usecols=(0, 1, 3, 5))  # t, RAm exc (v0), RA exc (v2), nXII (v4)
    ges = np.loadtxt(os.path.join(out, fg), usecols=(0, 1))        # pressure beta (v0), tension drive (v4)
    snd = np.loadtxt(os.path.join(out, fs))
    tg = (np.arange(len(ges)) + 1) * DT_NEURAL
    ts = np.arange(len(snd)) / FS_SOUND

    fig, ax = plt.subplots(3, 1, figsize=(7.2, 7), sharex=True,
                           gridspec_kw={"height_ratios": [1, 1, 1.3]})
    ax[0].plot(neu[:, 0], neu[:, 1], color=C[0], lw=1.2, label="RAm exc")
    ax[0].plot(neu[:, 0], neu[:, 2], color=C[1], lw=1.2, label="RA exc")
    ax[0].plot(neu[:, 0], neu[:, 3], color=C[2], lw=1.2, label="nXII")
    ax[0].set_ylabel("population activity (a.u.)")
    ax[0].legend(ncol=3, loc="upper right", fontsize=8)
    ax[0].set_title(f"{label}: neural activity, motor gestures and synthetic sound", loc="left", color=INK)

    ax[1].plot(tg, ges[:, 0], color=C[0], lw=1.2, label="pressure (beta)")
    ax[1].plot(tg, ges[:, 1], color=C[2], lw=1.2, label="tension drive (nXII)")
    ax[1].set_ylabel("gesture (a.u.)")
    ax[1].legend(ncol=2, loc="upper right", fontsize=8)

    x = snd - snd.mean()
    S, f, t = mlab.specgram(x, NFFT=512, Fs=FS_SOUND, noverlap=448)
    SdB = 10 * np.log10(S + 1e-300)
    SdB -= SdB.max()                                    # dB re. spectrogram maximum
    ax[2].pcolormesh(t, f, SdB, cmap="Greys", vmin=-70, vmax=0, shading="auto", rasterized=True)
    ax[2].set_ylim(0, 9000); ax[2].set_ylabel("frequency (Hz)"); ax[2].set_xlabel("time (s)")
    ax[2].grid(False)
    ax[2].set_xlim(0, 4)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(figdir, f"gesture_{key}.{ext}"), dpi=200)
    plt.close(fig)
    print("wrote", key)
