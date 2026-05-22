import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import wavfile

matplotlib.rcParams["pgf.texsystem"] = "pdflatex"
# Lecture du fichier WAV
fe, signal = wavfile.read(sys.argv[1])

# Si stéréo → conversion en mono
if signal.ndim > 1:
    signal = signal.mean(axis=1)

t = [i * (1 / fe) for i in range(len(signal))]
print(t[-1])
plt.plot(t, signal)
plt.title("Si enregistré")
plt.show()
