import numpy as np
from numpy.random import random
from scipy.io import wavfile


def low_pass(samples, S=1.0, b=1.0):
    """Renvoie un passe bas par moyenne mobile
    de "samples"
    de Stretch factor "S"
    de Blend-Factor "b" """

    for i in range(len(samples)):
        if random() < b:
            if random() < 1 / S:
                samples[i] = 0.5 * (samples[i] + samples[i - 1])
            else:
                samples[i] = samples[i]
        else:
            if random() < 1 / S:
                samples[i] = -0.5 * (samples[i] + samples[i - 1])
            else:
                samples[i] = -samples[i]
    return samples


def karplus_strong(waveform, number_samples, S=1.0, b=1.0):
    """Renvoie un sons avec la méthode de karplus-strong
    d'extrait sonore "waveform"
    de période "len(waveform)"
    de longueur "number_samples" """

    output_samples = []
    for _ in range(number_samples // len(waveform)):
        waveform = low_pass(waveform, S, b)
        output_samples += waveform

    return np.array(output_samples)


def karplus_strong_with_noise(
    name, duration, frequency, sampling_rate=44100, S=1.0, b=1.0
):
    """Écrit un sons avec la méthode de karplus-strong
    de nom de fichier "name"
    de fréquence "frequency"
    de durée "duration"
    de fréquence d'échantillonnage "sampling_rate" """

    noise_samples = [random() * 2 - 1 for _ in range(sampling_rate // frequency)]
    pluck_samples = karplus_strong(noise_samples, int(sampling_rate * duration), S, b)
    wavfile.write(name, sampling_rate, pluck_samples)

    wavfile.write(name, sampling_rate, pluck_samples)


karplus_strong_with_noise("output_file.wav", 3.3, 147)
