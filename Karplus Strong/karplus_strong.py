import numpy as np
from scipy.io import wavfile
from random import random
from math import sin

def low_pass(samples, a = 0.5, b = 1.0):
	""" Renvoie un passe bas par moyenne mobile
	de "samples"
	de constante de lissage "a"
	de Blend-Factor "b" """
	
	for i in range(len(samples)):
		samples[i] = (1 - 2*(random()>b))*(a*samples[i] + (1-a)*samples[i-1])
		
	return samples

def karplus_strong(waveform, number_samples, a = 0.5, b = 1.0):
	""" Renvoie un sons avec la méthode de karplus-strong
	d'extrait sonore "waveform"
	de période "len(waveform)"
	de longueur "number_samples" """
	
	output_samples = []
	for _ in range(number_samples // len(waveform)):
		waveform = low_pass(waveform, a, b)
		output_samples += waveform
	
	return np.array(output_samples)

def karplus_strong_with_noise(name, duration, frequency, sampling_rate = 44100, a = 0.5, b = 1.0):
	""" Écrit un sons avec la méthode de karplus-strong
	de nom de fichier "name"
	de fréquence "frequency"
	de durée "duration"
	de fréquence d'échantillonnage "sampling_rate" """
	
	noise_samples = [random() * 2 - 1 for _ in range(sampling_rate//frequency)]
	pluck_samples = karplus_strong(noise_samples, int(sampling_rate * duration), a, b)
	wavfile.write(name, sampling_rate, pluck_samples)
	wavfile.write("noise.wav", sampling_rate, np.array(noise_samples))

karplus_strong_with_noise("output_file.wav", 2, 110, a = 0.5, b = 1.0)
