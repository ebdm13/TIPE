import matplotlib.pyplot as plt
import numpy as np


def read_data(filename):
    with open(filename, "rb") as f:
        samplerate = np.fromfile(f, np.int32, 1)[0]
        size = np.fromfile(f, np.int32, 1)[0]
        data = np.fromfile(f, np.float32, size)
    return samplerate, size, data


def read_mult_data(filename):
    with open(filename, "rb") as f:
        samplerate = np.fromfile(f, np.int32, 1)[0]
        n = np.fromfile(f, np.int32, 1)[0]
        size = np.fromfile(f, np.int32, 1)[0]
        dx = np.fromfile(f, np.float32, 1)[0]

        data = np.fromfile(f, np.float32, n * size)
    data = data.reshape((n, size))
    return samplerate, n, size, dx, data


_, _, n, T, tab = read_mult_data("vars.bin")
c_s, c_d, alpha_s, alpha_d, g_s, g_d = (tab[0], tab[1], tab[2], tab[3], tab[4], tab[5])
f = [i * T for i in range(n)]


noms = ["c_s", "c_d", "alpha_s", "alpha_d", "g_s", "g_d"]
donnees = [c_s, c_d, alpha_s, alpha_d, g_s, g_d]

fig, axes = plt.subplots(3, 2, figsize=(10, 8))

for ax, data, nom in zip(axes.flat, donnees, noms):
    ax.plot(f[1:], data[1:])
    ax.set_title(nom)
    ax.grid(True)

plt.tight_layout()
plt.show()
