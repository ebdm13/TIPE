import numpy as np
import matplotlib.pyplot as plt
from scipy.io import wavfile

fs, signal = wavfile.read("output_file.wav")
w = np.abs(np.fft.fft(signal))
w = w/np.max(w)
fr = np.fft.fftfreq(len(w)) * fs
plt.plot(fr, w)

plt.title('Amplitude du signal')
plt.xlabel('Freqence (Hz)')
plt.ylabel('Amplitude')
plt.axis([0, 5000, 0, 1.02])

plt.grid()
plt.show()
