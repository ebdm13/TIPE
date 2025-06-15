import numpy as np
import matplotlib.pyplot as plt
from scipy.io import wavfile
from scipy.signal import welch

nperseg = 1024
fs, signal = wavfile.read("Test/ré_synth.wav")

k = 6
for i in range(k):
	if i==0 : start = 0
	else    : start = 2**(i-k)*len(signal)
	fr, psd_values = welch(signal[int(start):][:nperseg], fs, nperseg=nperseg)
	plt.semilogy(fr, psd_values, label=f'{round(start/fs,2)} s')

plt.title('Power Spectral Density (PSD)')
plt.xlabel('Fréquence (Hz)')
plt.ylabel('PSD (V$^2$/Hz)')

plt.legend()
plt.grid()
plt.show()
