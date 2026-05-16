import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import Slider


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


_, _, tab1 = read_data("in.bin")
sr, n, size, dx, tab = read_mult_data("out_mult.bin")

t_end = size / sr
x_end = n * dx
print(x_end)
t0 = 0.0
i_t = round(t0 * sr)

x_last = x_end
n_x = int(x_last / dx)

x = [i * dx for i in range(n_x)]
t_tab = [i * (1 / sr) for i in range(size)]

y = tab[:, i_t]
selected_ix = n_x // 2

fig, (ax, ax2) = plt.subplots(2, 1)
plt.subplots_adjust(bottom=0.25, hspace=0.35)

y_max = max(max(row) for row in tab)
y_min = min(min(row) for row in tab)
ax.set_ylim(y_min, y_max)

(line,) = ax.plot(x, y, picker=True)

# point rouge sélectionné
(point,) = ax.plot(
    x[selected_ix],
    tab[selected_ix][i_t],
    marker="o",
    linestyle="",
    color="red",
    markersize=8,
)

ax.set_xlabel("x en m")
ax.set_ylabel("y en m")
title = ax.set_title(f"t = {t0:.6f} s")

# graphe temporel
(line2,) = ax2.plot(t_tab, tab[selected_ix])
time_marker = ax2.axvline(t0, color="black", linewidth=1)
ax2.set_xlabel("t en s")
ax2.set_ylabel("y")
ax2.set_title(f"x = {x[selected_ix]:.4f} m")

# slider
ax_slider = plt.axes([0.2, 0.1, 0.6, 0.03])
slider = Slider(
    ax=ax_slider,
    label="t (s)",
    valmin=0,
    valmax=t_end,
    valinit=t0,
)


def update(val):
    global i_t
    t = slider.val
    i_t = round(t * sr)
    i_t = max(0, min(i_t, len(tab[0]) - 1))

    y = [tab[i][i_t] for i in range(n_x)]
    line.set_ydata(y)

    # point rouge qui suit vraiment le mouvement
    point.set_data([x[selected_ix]], [tab[selected_ix][i_t]])

    time_marker.set_xdata([t])
    title.set_text(f"t = {t:.6f} s")
    fig.canvas.draw_idle()


slider.on_changed(update)


def onclick(event):
    global selected_ix, i_t

    if event.inaxes != ax:
        return
    if event.xdata is None:
        return

    # conversion x -> index
    selected_ix = int(round(event.xdata / dx))
    selected_ix = max(0, min(selected_ix, n_x - 1))

    # mise à jour graphe temporel
    line2.set_ydata(tab[selected_ix])
    ax2.set_title(f"x = {x[selected_ix]:.4f} m")

    # mise à jour point rouge immédiatement
    point.set_data([x[selected_ix]], [tab[selected_ix][i_t]])

    fig.canvas.draw_idle()


fig.canvas.mpl_connect("button_press_event", onclick)

plt.show()
