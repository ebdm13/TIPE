import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import wavfile

matplotlib.rcParams["pgf.texsystem"] = "pdflatex"


def afficher_spectre(signal, fe):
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
    plt.title("Spectre du son enregistré")
    plt.grid(True)
    plt.show()


# Lecture du fichier WAV
fe, signal = wavfile.read(sys.argv[1])

# Si stéréo → conversion en mono
if signal.ndim > 1:
    signal = signal.mean(axis=1)

afficher_spectre(signal, fe)
