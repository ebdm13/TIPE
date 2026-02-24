import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import Slider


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


_, tab1 = read_data("in.txt")
sr, dx, n, tab = read_mult_data("out_mult.txt")
print("n", n)
t_end = len(tab[0]) / sr
x_end = n * dx
print(f"t_end: {t_end}, x_end: {x_end}")

t0 = 0.0
i_t = int(t0 * sr)
x_last = x_end
n_x = int(x_last / dx)
y = []

for i in range(n_x):
    y.append(tab[i][i_t])

x = [i * dx for i in range(n_x)]
t_tab = [i * (1 / sr) for i in range(len(tab1))]
plt.plot(t_tab, tab1)
# plt.plot(t_tab, tab[150])
# plt.plot(x, y)
# plt.xlabel("x en m")
# plt.ylabel("y en m")
# plt.title(f"t = {t}s")
plt.show()
#
fig, ax = plt.subplots()
plt.subplots_adjust(bottom=0.25)

y_max = max(max(row) for row in tab)
y_min = min(min(row) for row in tab)
ax.set_ylim(y_min, y_max)

(line,) = ax.plot(x, y)
ax.set_xlabel("x en m")
ax.set_ylabel("y en m")
title = ax.set_title(f"t = {t0:.6f} s")

# --- Slider ---
ax_slider = plt.axes([0.2, 0.1, 0.6, 0.03])
slider = Slider(
    ax=ax_slider,
    label="t (s)",
    valmin=0,
    valmax=t_end,
    valinit=t0,
)


def update(val):
    t = slider.val
    i_t = int(t * sr)
    if i_t >= len(tab[0]):
        i_t = len(tab[0]) - 1

    y = [tab[i][i_t] for i in range(n_x)]
    line.set_ydata(y)
    title.set_text(f"t = {t:.6f} s")
    fig.canvas.draw_idle()


slider.on_changed(update)

# plt.show()
