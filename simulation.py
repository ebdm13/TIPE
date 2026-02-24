import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
from scipy.io import wavfile

# variables phyique
L = 0.65
mu = 0.03
f = 246.94
T = 4 * mu * (L * f) ** 2
c = np.sqrt(T / mu)
l = 5
fe = 44100
dt = 1 / fe
dx = c * dt
g = np.exp(-dt * l / 2)
N = int(L / dx) + 1

# variable de simulation
duree = 2
fps = 60
anim_step = int(1 / (fps * dt))
anim_frames = duree * fps

x = np.linspace(0, L, N)
t = np.arange(0, duree, dt)


def init_wav(x_0, y_0):
    s_0 = np.zeros(N)
    for i in range(N):
        if x[i] <= x_0:
            s_0[i] = y_0 / x_0 * x[i]
        else:
            s_0[i] = y_0 / (L - x_0) * (L - x[i])

    return s_0


def update_partial_waves(y_g, y_d):
    y_g_new = np.roll(y_g, -1)
    y_d_new = np.roll(y_d, 1)

    y_d_new[0] = -y_g_new[0]
    y_g_new[-1] = -y_d_new[-1]

    return g * y_g_new, g * y_d_new


def render(s_0, x_1):
    y_g, y_d = s_0 / 2, s_0 / 2
    y_list = [s_0]
    y_g_list = [s_0 / 2]
    y_d_list = [s_0 / 2]
    num_frames = int(duree / dt)
    i_1 = int(x_1 / dx)
    son = [s_0[i_1]]

    for frame in range(num_frames):
        # y_g, y_d = update_partial_waves(y_g, y_d)
        y_g, y_d = update_partial_waves(y_g, y_d)
        y_g_list.append(y_g)
        y_d_list.append(y_d)
        y = y_g + y_d
        y_list.append(y)
        son.append(y_d[0])
    return y_list, son, y_g_list, y_d_list


x_1 = 2 * dx
x_0 = 0.1
y_0 = 0.1
s_0 = init_wav(x_0, y_0)
y_list, son, y_g_list, y_d_list = render(s_0, x_1)

fig, (ax1, ax2) = plt.subplots(2, 1)
(y_graph,) = ax1.plot([], [], "bo-", label="corde", lw=2)
(point,) = ax1.plot([], [], "ro")
(x_1_graph,) = ax2.plot([], [], "b-", lw=2)
(point_1,) = ax2.plot([], [], "ro")
ax1.set_xlim(0, L)
ax1.set_ylim(-y_0, y_0)

ax2.set_xlim(0, duree)
ax2.set_ylim(-y_0, y_0)

# plt.plot(x, y_list[1], "bo-", label="y(x, dt)", lw=2)
# plt.plot(x, y_g_list[1], label="y_g(x, dt)", lw=2)
# plt.plot(x, y_d_list[1], label="y_d(x, dt)", lw=2)
# plt.xlabel("x en m")
# plt.ylabel("y en m")
# plt.legend()
# plt.show()


def animate(frame):
    i_1 = int(x_1 / dx)
    k = frame * anim_step
    t_step = 70
    y_graph.set_data(x, y_list[k])
    point.set_data([x[i_1]], [y_list[k][i_1]])
    x_1_graph.set_data(t[: k + 1 : t_step], son[: k + 1 : t_step])
    point_1.set_data([t[k + 1]], [son[k + 1]])
    return y_graph, point, x_1_graph, point_1


ani = FuncAnimation(
    fig, animate, frames=anim_frames, interval=int(1000 / fps), blit=True
)
ax1.set_title("Simulation de corde vibrante par guides d'ondes")
ax1.set_xlabel("x")
ax1.set_ylabel("y(x, t)")
ax1.legend()
ax1.grid(True)

ax2.set_title("Elongation d'un point")
ax2.set_xlabel("t")
ax2.set_ylabel("y(x_1, t)")
ax1.legend()
ax1.grid(True)
plt.show()
wavfile.write("onde_partielle.wav", 44100, np.array(son) / y_0)
