import numpy as np
import matplotlib.pyplot as plt
from scipy.io import wavfile

fs, signal = wavfile.read("output_file.wav")
fr = [fs*i for i in range(len(signal))]
plt.plot(fr, signal)

plt.title('Amplitude du signal')
plt.xlabel('Temps (t)')
plt.ylabel('Amplitude')

plt.grid()
plt.show()
