import matplotlib.pyplot as plt
import numpy as np


def read_data(filename):
    with open(filename, "rb") as f:
        samplerate = np.fromfile(f, np.int32, 1)[0]
        size = np.fromfile(f, np.int32, 1)[0]
        data = np.fromfile(f, np.float32, size)
    return samplerate, size, data


sr, n, data = read_data("test_conv1.bin")
_, _, data2 = read_data("test_conv2.bin")


plt.plot(data)
plt.plot(data2)
plt.show()
