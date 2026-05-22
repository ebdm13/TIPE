import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import wavfile
from scipy.signal import spectrogram

matplotlib.rcParams["pgf.texsystem"] = "pdflatex"


def afficher_sonogramme(fichier_wav):
    """
    Affiche le sonogramme d'un fichier WAV.

    Paramètre
    ----------
    fichier_wav : str
        Chemin vers le fichier .wav
    """

    # Lecture du fichier WAV
    fe, signal = wavfile.read(fichier_wav)

    # Si stéréo → conversion en mono
    if signal.ndim > 1:
        signal = signal.mean(axis=1)

    # Calcul du spectrogramme
    frequences, temps, Sxx = spectrogram(signal, fs=fe)

    # Affichage
    plt.figure(figsize=(10, 5))
    plt.pcolormesh(
        temps, frequences, 10 * np.log10(Sxx), shading="gouraud", cmap="viridis"
    )

    plt.ylabel("Fréquence (Hz)")
    plt.xlabel("Temps (s)")
    plt.title("Sonogramme du son enregistré")
    plt.colorbar(label="Puissance (dB)")
    plt.tight_layout()
    plt.show()


afficher_sonogramme(sys.argv[1])
