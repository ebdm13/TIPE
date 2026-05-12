import matplotlib.pyplot as plt
import numpy as np


def afficher_spectre(signal, fe=1.0):
    """
    Affiche le spectre d'un signal réel.

    Paramètres
    ----------
    signal : array-like
        Tableau contenant les échantillons du signal.
    fe : float
        Fréquence d'échantillonnage (Hz). Par défaut : 1 Hz.
    """

    # Conversion en tableau numpy
    signal = np.asarray(signal)

    # Nombre d'échantillons
    N = len(signal)

    # Transformée de Fourier
    spectre = np.fft.fft(signal)

    # Fréquences associées
    frequences = np.fft.fftfreq(N, d=1 / fe)

    # On garde uniquement les fréquences positives
    indices = frequences >= 0
    frequences = frequences[indices]
    amplitudes = np.abs(spectre[indices]) / N

    # Affichage
    plt.figure(figsize=(8, 4))
    plt.plot(frequences, amplitudes)
    plt.xlabel("Fréquence (Hz)")
    plt.ylabel("Amplitude")
    plt.title("Spectre du signal")
    plt.grid(True)
    plt.show()


def read_data(filename):
    with open(filename, "rb") as f:
        samplerate = np.fromfile(f, np.int32, 1)[0]
        size = np.fromfile(f, np.int32, 1)[0]
        data = np.fromfile(f, np.float32, size)
    return samplerate, size, data


def read_mult_data(filename):
    with open(filename, "rb") as f:
        samplerate = np.fromfile(f, np.int32, 1)[0]
        n = np.fromfile(f, np.int32, 1)[0]
        size = np.fromfile(f, np.int32, 1)[0]
        dx = np.fromfile(f, np.float32, 1)[0]

        data = np.fromfile(f, np.float32, n * size)
    data = data.reshape((n, size))
    return samplerate, n, size, dx, data


_, _, tab1 = read_data("in.bin")
sr, n, size, dx, tab = read_mult_data("out_mult.bin")

print(f"n: {n}, size: {size}\n")

t_end = size / sr
x_end = n * dx

print(f"t_end: {t_end}, x_end: {x_end}")

t0 = 0.0
i_t = round(t0 * sr)

# Extraction colonne instantanée
y = tab[:, i_t]

# Axes
x = np.arange(n) * dx
t_tab = np.arange(size) / sr

plt.plot(t_tab, tab1)
# plt.plot(x, y)

plt.show()
afficher_spectre(tab1, sr)
#
