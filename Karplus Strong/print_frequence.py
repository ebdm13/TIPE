import numpy as np
import matplotlib.pyplot as plt
from scipy.io import wavfile

fs, signal = wavfile.read("Test/ré.wav")
w = np.abs(np.fft.fft(signal))
w /= np.max(w)
fr = np.fft.fftfreq(len(w)) * fs
plt.plot(fr, w, label="sons testé")

fs, signal = wavfile.read("Test/ré_synth.wav")
w = np.abs(np.fft.fft(signal))
w /= np.max(w)
fr = np.fft.fftfreq(len(w)) * fs
plt.plot(fr, w, label="sons synthétisé")

plt.title('Amplitude du signal')
plt.xlabel('Freqence (Hz)')
plt.ylabel('Amplitude')
plt.axis([0, 5000, 0, 1.02])

plt.legend()
plt.grid()
plt.show()
