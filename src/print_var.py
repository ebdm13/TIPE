import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

matplotlib.rcParams["pgf.texsystem"] = "pdflatex"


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
y_labels = ["c (m/s)", "c (m/s)", "alpha (1/m)", "alpha (1/m)"]
x_labels = ["freq (Hz)", "freq (Hz)", "freq (Hz)", "freq (Hz)"]

# fig, axes = plt.subplots(2, 2, figsize=(10, 8))

# for ax, data, nom, x_label, y_label in zip(
#     axes.flat, donnees[:-2], noms[:-2], x_labels, y_labels
# ):
#     ax.plot(f[1:], data[1:])
#     ax.set_ylabel(y_label)
#     ax.set_xlabel(x_label)
#     ax.set_title(nom)
#     ax.grid(True)

# plt.tight_layout()
# plt.show()

x = np.linspace(0, 0.65, 100)
# Étendre les dimensions pour le broadcasting
x_2d = x[:, np.newaxis]  # shape (100, 1)
g_s_2d = g_s[np.newaxis, :]  # shape (1, 50001)
g_d_2d = g_d[np.newaxis, :]  # shape (1, 50001)
alpha_s_2d = alpha_s[np.newaxis, :]  # shape (1, 50001)
alpha_d_2d = alpha_d[np.newaxis, :]  # shape (1, 50001)

# Calculer q(ω, x)
q = (g_d_2d / g_s_2d) * np.exp(x_2d * (alpha_s_2d - alpha_d_2d))  # shape (100, 50001)
plt.pcolormesh(x, f[1:], np.log10(q[:, 1:].T))
plt.ylabel("Fréquence (Hz)")
plt.xlabel("x en m")
# plt.title("Sonogramme du son enregistré")
cbar = plt.colorbar(label=f"log(Q)")
cbar.locator = ticker.MaxNLocator(nbins=20)  # 10 graduations
cbar.update_ticks()  # Applique les changements
plt.tight_layout()
plt.show()
