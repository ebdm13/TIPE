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


def read_data(filename: str):
    with open(filename, "r") as file:
        content = file.read()
        s = content.split("\n")
        samplerate = int(s[0])
        tab = list(map(float, s[1].split(" ")[:-1]))
    return samplerate, tab


def read_mult_data(filename: str):
    with open(filename, "r") as file:
        content = file.read()
        s = content.split("\n")
        samplerate, dx = s[0].split(" ")
        samplerate = int(samplerate)
        dx = float(dx)
        n = len(s)
        tab = []
        for i in range(1, len(s) - 1):
            tab.append(list(map(float, s[i].split(" ")[:-1])))
    return samplerate, dx, n - 2, tab


_, tab1 = read_data("in.txt")
sr, dx, n, tab = read_mult_data("out_mult.txt")
print("n", n)
t_end = len(tab[0]) / sr
x_end = n * dx
print(f"t_end: {t_end}, x_end: {x_end}")

t0 = 0.0
i_t = int(t0 * sr)
x_last = x_end
n_x = int(x_last / dx)
y = []

for i in range(n_x):
    y.append(tab[i][i_t])

x = [i * dx for i in range(n_x)]
t_tab = [i * (1 / sr) for i in range(len(tab1))]
plt.plot(t_tab, tab1)
# plt.plot(t_tab, tab[150])
# plt.plot(x, y)
# plt.xlabel("x en m")
# plt.ylabel("y en m")
# plt.title(f"t = {t}s")
plt.show()
afficher_spectre(tab1, sr)
#
