"""Plot CSV values computed by hw3.c. No filter design/resampling/FFT here."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
RESULTS, FIGURES = ROOT / "results", ROOT / "figures"
FIGURES.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 11, "axes.grid": True, "grid.alpha": 0.22,
                     "figure.dpi": 120, "savefig.dpi": 150})

def csv(name):
    return np.genfromtxt(RESULTS / name, delimiter=",", names=True)

def save(fig, name):
    fig.savefig(FIGURES / name, bbox_inches="tight")
    plt.close(fig)

a, full = csv("response_audio.csv"), csv("response_full.csv")
fig, axs = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
axs[0, 0].plot(full["omega_over_pi"], full["magnitude"])
axs[0, 0].set(xlabel=r"$\omega/\pi$ (at 3.528 MHz)", ylabel=r"$|H(e^{j\omega})|$",
              title="Full digital frequency range", xlim=(0, 1))
axs[0, 1].plot(a["freq_hz"] / 1000, a["magnitude"])
axs[0, 1].axhline(80, color="gray", ls=":", label="DC gain = 80")
axs[0, 1].set(xlabel="Physical frequency (kHz)", ylabel=r"$|H|$", title="Audio-band detail", xlim=(0, 22.05))
axs[0, 1].legend()
for ax in axs[1, :]:
    ax.plot(a["freq_hz"] / 1000, a["relative_db"], label="1025-tap Hamming FIR")
    ax.axvline(4, color="#b44727", ls="--", label=r"Design $f_c$ = 4 kHz")
    ax.set(xlabel="Physical frequency (kHz)", ylabel=r"$20\log_{10}(|H|/80)$ (dB)")
axs[1, 0].set(title="Finite transition band", xlim=(0, 22.05), ylim=(-100, 3))
axs[1, 1].set(title="Passband and aliasing boundary", xlim=(0, 8), ylim=(-30, 1))
axs[1, 0].legend(fontsize=9)
fig.suptitle("44100 to 8000 Hz: L = 80, M = 441, P = 1025", fontsize=15)
save(fig, "filter_response.png")

h = csv("coefficients.csv")
fig, ax = plt.subplots(figsize=(10, 3.5), constrained_layout=True)
ax.plot(h["n"], h["h"])
ax.axvline(512, color="gray", ls="--", label="Symmetry center n = 512")
ax.set(xlabel="High-rate sample index n", ylabel="h[n]", title="Causal linear-phase FIR impulse response")
ax.legend()
save(fig, "impulse_response.png")

w = csv("waveforms.csv")
fig, axs = plt.subplots(2, 1, figsize=(11, 6), constrained_layout=True, sharex=True)
for channel, ax in zip(("left", "right"), axs):
    for signal, label in ((0, "Input 44.1 kHz"), (1, "Output 8 kHz")):
        rows = w[w["signal"] == signal]
        ax.plot(rows["time_s"] * 1000, rows[channel], label=label, linewidth=1.1, alpha=0.85)
    ax.set(ylabel="Amplitude / full scale", title=channel.title() + " channel", xlim=(0, 40))
    ax.legend(loc="upper right")
axs[-1].set_xlabel("Time (ms); causal FIR delay is retained")
save(fig, "waveforms.png")

si, so = csv("spectrogram_input.csv"), csv("spectrogram_output.csv")
metrics = np.genfromtxt(RESULTS / "audio_metrics.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
duration = float(np.max(metrics["seconds"]))
fig, axs = plt.subplots(2, 2, figsize=(12, 7), constrained_layout=True)
for col, (data, title, top) in enumerate(((si, "Input 44.1 kHz", 12), (so, "Output 8 kHz", 4))):
    times, freqs = np.unique(data["time_s"]), np.unique(data["freq_hz"])
    for row, channel in enumerate(("left_dbfs", "right_dbfs")):
        z = data[channel].reshape(len(times), len(freqs)).T
        im = axs[row, col].pcolormesh(times, freqs / 1000, z, shading="auto", cmap="magma", vmin=-100, vmax=-10)
        axs[row, col].grid(False)
        axs[row, col].set(title=title + (" / Left" if row == 0 else " / Right"),
                         xlabel="Time (s)", ylabel="Frequency (kHz)", ylim=(0, top), xlim=(0, duration))
fig.colorbar(im, ax=axs, label="Hann-window amplitude (dBFS)", shrink=0.9)
save(fig, "spectrograms.png")

t = csv("tone_test.csv")
fig, ax = plt.subplots(figsize=(10, 4), constrained_layout=True)
ax.plot(t["input_hz"] / 1000, t["expected_gain"], "o-", label="From FIR frequency response")
ax.plot(t["input_hz"] / 1000, t["measured_gain"], "x", markersize=9, label="Measured converted tone")
ax.axvline(4, color="#b44727", ls="--", label="Output Nyquist = 4 kHz")
ax.set(xlabel="Input tone frequency (kHz)", ylabel="Amplitude gain", title="Tone test includes residual aliasing above 4 kHz")
ax.legend()
save(fig, "tone_validation.png")
print("Wrote five figures to", FIGURES)
