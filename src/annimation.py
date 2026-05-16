import matplotlib.animation as animation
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


# =========================
# Chargement des données
# =========================

_, _, tab1 = read_data("in.bin")
sr, n, size, dx, tab = read_mult_data("out_mult.bin")

t_end = size / sr
x_end = n * dx

n_x = int(x_end / dx)

x = np.arange(n_x) * dx
t_tab = np.arange(size) / sr

# =========================
# Paramètres animation
# =========================

fps = 60  # images affichées par seconde
speed = 2  # vitesse réelle

# nombre d'échantillons avancés à chaque frame
samples_per_frame = speed * sr / fps

# =========================
# État initial
# =========================

frame_index = 0.0
selected_ix = n_x // 2

# =========================
# Figure
# =========================

fig, (ax, ax2) = plt.subplots(2, 1)
plt.subplots_adjust(hspace=0.35)

y_max = np.max(tab)
y_min = np.min(tab)

ax.set_ylim(y_min, y_max)

# profil spatial initial
(line,) = ax.plot(x, tab[:, 0])

# point rouge
(point,) = ax.plot(
    x[selected_ix],
    tab[selected_ix, 0],
    marker="o",
    linestyle="",
    color="red",
    markersize=8,
)

ax.set_xlabel("x en m")
ax.set_ylabel("y en m")

title = ax.set_title("t = 0.000000 s")

# =========================
# Graphe temporel
# =========================

(line2,) = ax2.plot(t_tab, tab[selected_ix])

time_marker = ax2.axvline(0, color="black", linewidth=1)

ax2.set_xlabel("t en s")
ax2.set_ylabel("y")

ax2.set_title(f"x = {x[selected_ix]:.4f} m")

# =========================
# Animation
# =========================


def update(frame):
    global frame_index

    i_t = int(frame_index) % size
    t = i_t / sr

    # profil spatial
    line.set_ydata(tab[:, i_t])

    # point rouge
    point.set_data(
        [x[selected_ix]],
        [tab[selected_ix, i_t]],
    )

    # curseur temps
    time_marker.set_xdata([t])

    title.set_text(f"t = {t:.6f} s")

    # avance temporelle
    frame_index += samples_per_frame

    return line, point, time_marker


ani = animation.FuncAnimation(
    fig,
    update,
    interval=1000 / fps,  # en ms
    blit=False,
)

# =========================
# Interaction souris
# =========================


def onclick(event):
    global selected_ix

    if event.inaxes != ax:
        return

    if event.xdata is None:
        return

    selected_ix = int(round(event.xdata / dx))
    selected_ix = max(0, min(selected_ix, n_x - 1))

    line2.set_ydata(tab[selected_ix])

    ax2.set_title(f"x = {x[selected_ix]:.4f} m")

    fig.canvas.draw_idle()


fig.canvas.mpl_connect("button_press_event", onclick)

plt.show()
