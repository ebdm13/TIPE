import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.rcParams["pgf.texsystem"] = "pdflatex"


def read_data(filename):
    with open(filename, "rb") as f:
        samplerate = np.fromfile(f, np.int32, 1)[0]
        size = np.fromfile(f, np.int32, 1)[0]
        data = np.fromfile(f, np.float32, size)
    return samplerate, size, data


sr, size, tab1 = read_data(sys.argv[1])

t_tab = np.arange(size) / sr

plt.xlabel("temps (s)")
plt.ylabel("y (m)")
plt.title("phi(t)")
plt.plot(t_tab, tab1)

plt.show()
