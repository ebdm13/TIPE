import matplotlib.pyplot as plt
import numpy as np


def read_data(filename: str):
    with open(filename, "r") as file:
        content = file.read()
        s = content.split("\n")
        samplerate = int(s[0])
        tab = list(map(float, s[1].split(" ")[:-1]))
    return samplerate, tab


def read_mult_data(filename: str):
    with open(filename, "r") as file:
        content = file.read()
        s = content.split("\n")
        samplerate, dx = s[0].split(" ")
        samplerate = int(samplerate)
        dx = float(dx)
        n = len(s)
        tab = []
        for i in range(1, len(s) - 1):
            tab.append(list(map(float, s[i].split(" ")[:-1])))
    return samplerate, dx, n - 2, tab


_, T, _, tab = read_mult_data("vars.txt")
c_s, c_d, alpha_s, alpha_d, g_s, g_d = (tab[0], tab[1], tab[2], tab[3], tab[4], tab[5])
n = len(tab[0])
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
