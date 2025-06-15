import numpy as np
import matplotlib.pyplot as plt
from scipy.io import wavfile

fs, signal = wavfile.read("Test/ré.wav")
fr = fs/2*np.arange(len(signal))
plt.plot(fr, signal/max(signal), label="sons testé")

fs, signal = wavfile.read("Test/ré_synth.wav")
fr = fs/2*np.arange(len(signal))
plt.plot(fr, signal/max(signal), label="sons synthétisé")

plt.title('Amplitude du signal')
plt.xlabel('Temps (s)')
plt.ylabel('Amplitude')

plt.legend()
plt.grid()
plt.show()
